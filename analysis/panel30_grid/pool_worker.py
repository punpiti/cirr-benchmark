"""Pull panel30 jobs from a local or SSH coordinator; retain unsent results.

Use the genome environment Python. --root points to the SAME original run
snapshot copied to the worker. This adapter never edits scientific sources.
"""
from __future__ import annotations

import argparse
import base64
from concurrent.futures import ProcessPoolExecutor
import fcntl
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import platform
import shlex
import signal
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parent))
from pool_queue import verify_snapshot, signature

GRID = None


def load_grid(root):
    global GRID
    metadata = verify_snapshot(root)
    # Match all recorded conda packages/builds before allowing cross-host work.
    env_root = Path(sys.executable).resolve().parents[2]
    for name, expected in metadata['environments'].items():
        installed = {}
        for record_path in (env_root / name / 'conda-meta').glob('*.json'):
            record = json.loads(record_path.read_text())
            installed[record['name']] = record
        for record in expected:
            if any(installed.get(record['name'], {}).get(k) != record.get(k) for k in ('name', 'version', 'build')):
                raise ValueError(f'environment package mismatch: {name}/{record["name"]}')
    snap = root / 'snapshot'
    os.environ.update(BENCH_SCRIPTS=str(snap / 'scripts'),
                      BENCH_COMMIT=metadata['bench_commit'],
                      PANEL30_DATA_DIR=str(snap / 'data/mtdna_panel30'))
    for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
        os.environ[name] = '1'
    script = snap / 'analysis/panel30_grid/run_panel30_grid.py'
    spec = importlib.util.spec_from_file_location('frozen_panel30', script)
    GRID = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(GRID)
    # Avoid recording missing tool installations as scientific failures.
    import ext_mia, ext_pilon, ext_novoplasty, ext_getorganelle
    executables = [ext_mia.MIA_BIN, ext_mia.MA_BIN, ext_pilon.BWA, ext_pilon.SAMTOOLS,
                   ext_pilon.JAVA, ext_getorganelle.GETORGANELLE_PYTHON, ext_getorganelle.GETORGANELLE_BIN]
    for tool in executables:
        if not Path(tool).is_file() or not os.access(tool, os.X_OK):
            raise ValueError(f'missing executable: {tool}')
    for tool in (ext_pilon.PILON_JAR, ext_novoplasty.NOVOPLASTY_PL):
        if not Path(tool).is_file():
            raise ValueError(f'missing tool: {tool}')
    return GRID.execution_contract()


def compute(job):
    # Pool children must not inherit the coordinator loop's SIGTERM handler.
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    return GRID.run_job(job)


def atomic_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_suffix('.tmp')
    with temp.open('w') as handle:
        json.dump(value, handle)
        handle.flush()
        os.fsync(handle.fileno())
    temp.replace(path)
    directory = os.open(path.parent, os.O_RDONLY)
    try:
        os.fsync(directory)
    finally:
        os.close(directory)


class Client:
    def __init__(self, args, contract):
        self.base = {'owner': platform.node(), 'snapshot': signature(args.root), 'contract': contract}
        command = [args.coordinator_python, '-I', args.queue_script,
                   '--root', args.coordinator_root, 'rpc']
        self.command = (['ssh', '-o', 'BatchMode=yes', '-o', 'ConnectTimeout=10',
                         '-o', 'ServerAliveInterval=15', '-o', 'ServerAliveCountMax=2',
                         args.coordinator, shlex.join(command)] if args.coordinator else command)

    def call(self, request):
        proc = subprocess.run(self.command, input=json.dumps({**self.base, **request}),
                              text=True, capture_output=True, timeout=60)
        if proc.returncode:
            raise RuntimeError(proc.stderr[-2000:])
        return json.loads(proc.stdout)


MAX_SUBMITS_PER_BATCH = 200


def batch_pass(args, client, executor, spool, active, stopping, heartbeat_due):
    """One coordinator round trip: submit spooled results, renew leases when
    due, claim free slots and read pool status. Returns whether the pool has
    no unfinished jobs. Slot errors are raised after every successful slot is
    applied, so a granted claim is never dropped."""
    kinds, requests = [], []
    for path in sorted(spool.glob('*.json'))[:MAX_SUBMITS_PER_BATCH]:
        kinds.append(('submit', path))
        requests.append(json.loads(path.read_text()))
    if heartbeat_due:
        for claim in active.values():
            kinds.append(('heartbeat', claim))
            requests.append({'op': 'heartbeat', 'job': claim['job'], 'token': claim['token']})
    wanted = 0 if stopping else max(0, args.parallel + args.prefetch - len(active))
    kinds += [('claim', None)] * wanted + [('status', None)]
    requests += [{'op': 'claim'}] * wanted + [{'op': 'status'}]
    results = client.call({'op': 'batch', 'requests': requests})['results']
    finished, errors, pool_status = False, [], {}
    for (kind, item), response in zip(kinds, results):
        if 'error' in response:
            errors.append(f"{kind}: {response['error']}")
        elif kind == 'submit':
            # Replaced leases are explicitly retained for inspection.
            item.rename(item.with_suffix('.accepted' if response['accepted'] else '.superseded'))
        elif kind == 'heartbeat' and not response['accepted']:
            print(f'Lease replaced; late result will not overwrite pool: {item["job"]}', flush=True)
        elif kind == 'claim':
            if response['job'] is None:
                finished = response['finished']
            else:
                active[executor.submit(compute, (str(args.work_dir), *response['job']))] = response
        elif kind == 'status':
            pool_status = response
    atomic_json(args.work_dir / 'worker_status.json',
                {'host': platform.node(), 'pid': os.getpid(), 'active': len(active), 'stopping': stopping,
                 'updated_unix': time.time(), 'pool': pool_status})
    if errors:
        raise RuntimeError('; '.join(errors)[:2000])
    return finished


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--coordinator', help='SSH user@host; omit for a local coordinator')
    parser.add_argument('--coordinator-root', required=True)
    parser.add_argument('--coordinator-python', default='python3')
    parser.add_argument('--queue-script', required=True, help='absolute queue script path on coordinator')
    parser.add_argument('--parallel', type=int, default=4)
    parser.add_argument('--prefetch', type=int, default=0,
                        help='extra claimed jobs queued locally so a freed slot starts at once; '
                             'their leases are heartbeated like running jobs')
    parser.add_argument('--poll', type=float, default=2.0, help='seconds between loop passes while busy')
    parser.add_argument('--batch', action='store_true',
                        help='one coordinator RPC per loop pass (needs a coordinator with the batch op)')
    parser.add_argument('--work-dir', type=Path, required=True, help='local persistent results/spool, outside synchronised folders')
    parser.add_argument('--check', action='store_true', help='verify snapshot, environment and coordinator without claiming work')
    args = parser.parse_args()
    if args.parallel < 1:
        parser.error('parallel must be positive')
    if args.prefetch < 0 or args.poll <= 0:
        parser.error('prefetch must be >= 0 and poll > 0')
    args.root = args.root.resolve()
    args.work_dir = args.work_dir.resolve()
    if args.work_dir == args.root / 'panel30':
        parser.error('work-dir must be separate from historical panel30 outputs')
    args.work_dir.mkdir(parents=True, exist_ok=True)
    lock = (args.work_dir / '.worker.lock').open('a+')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    contract = load_grid(args.root)
    client = Client(args, contract)
    # Claim performs a strict contract check; --check uses heartbeat on a
    # nonexistent job to exercise the same check without reserving real work.
    client.call({'op': 'heartbeat', 'job': ['check'], 'token': 'check'})
    print(json.dumps({'preflight': 'pass', 'host': platform.node(), 'pool': client.call({'op': 'status'})}), flush=True)
    if args.check:
        return
    spool = args.work_dir / 'spool'
    spool.mkdir(exist_ok=True)
    stopping = False
    def stop(signum, frame):
        nonlocal stopping
        stopping = True
        print('Stopping claims; finishing and submitting current work.', flush=True)
    signal.signal(signal.SIGTERM, stop)
    signal.signal(signal.SIGINT, stop)
    active = {}
    last_heartbeat = 0
    # Linux workers inherit the already-verified frozen module through fork.
    import multiprocessing
    with ProcessPoolExecutor(max_workers=args.parallel, mp_context=multiprocessing.get_context('fork')) as executor:
        while True:
            # Persist each computed result before attempting any network upload.
            for future, claim in list(active.items()):
                if future.done():
                    row = future.result()
                    encoded = base64.b64encode((args.work_dir / row['theta_fasta']).read_bytes()).decode() if row['status'] == 'completed' else ''
                    atomic_json(spool / (claim['token'] + '.json'),
                                {'op': 'submit', 'job': claim['job'], 'token': claim['token'],
                                 'row': row, 'assembly': encoded})
                    del active[future]
            try:
                if args.batch:
                    heartbeat_due = time.monotonic() - last_heartbeat >= 45
                    finished = batch_pass(args, client, executor, spool, active, stopping, heartbeat_due)
                    if heartbeat_due:
                        last_heartbeat = time.monotonic()
                    if not active and not list(spool.glob('*.json')) and (stopping or finished):
                        print('Worker stopped cleanly.', flush=True)
                        break
                    time.sleep(args.poll if active else 10)
                    continue
                for path in sorted(spool.glob('*.json')):
                    response = client.call(json.loads(path.read_text()))
                    # Replaced leases are explicitly retained for inspection.
                    path.rename(path.with_suffix('.accepted' if response['accepted'] else '.superseded'))
                now = time.monotonic()
                if now - last_heartbeat >= 45:
                    for claim in active.values():
                        response = client.call({'op': 'heartbeat', 'job': claim['job'], 'token': claim['token']})
                        if not response['accepted']:
                            print(f'Lease replaced; late result will not overwrite pool: {claim["job"]}', flush=True)
                    last_heartbeat = now
                finished = False
                # Queued (prefetched) futures wait in the executor, so slots refill without a loop pass.
                while not stopping and len(active) < args.parallel + args.prefetch:
                    claim = client.call({'op': 'claim'})
                    if claim['job'] is None:
                        finished = claim['finished']
                        break
                    future = executor.submit(compute, (str(args.work_dir), *claim['job']))
                    active[future] = claim
                atomic_json(args.work_dir / 'worker_status.json',
                            {'host': platform.node(), 'pid': os.getpid(), 'active': len(active), 'stopping': stopping,
                             'updated_unix': time.time(), 'pool': client.call({'op': 'status'})})
                if not active and not list(spool.glob('*.json')) and (stopping or finished):
                    print('Worker stopped cleanly.', flush=True)
                    break
            except (OSError, RuntimeError, ValueError, subprocess.TimeoutExpired) as exc:
                print(f'Coordinator unavailable; retaining local results: {exc}', flush=True)
                time.sleep(10)
            time.sleep(args.poll if active else 10)


if __name__ == '__main__':
    main()
