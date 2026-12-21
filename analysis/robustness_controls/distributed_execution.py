"""Execution-only sharding of an immutable revision plan; methods stay frozen.

The original runner executes disjoint reduced plans. P8 collects durable rows;
i9 publishes its own artifacts before rows. Accepted terminal rows are never retried.
"""
import argparse
import fcntl
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def save(path, obj):
    path = Path(path)
    tmp = path.with_suffix('.tmp')
    with tmp.open('w') as h:
        json.dump(obj, h, indent=2)
        h.write('\n'); h.flush(); os.fsync(h.fileno())
    tmp.replace(path)


def rows(path):
    path = Path(path)
    if not path.exists():
        return []
    data = path.read_bytes()
    complete = data[:data.rfind(b'\n')+1]
    return [json.loads(line) for line in complete.splitlines() if line.strip()]


def key(job):
    return hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest()[:24]


def load_runner(root):
    # nsafe otherwise prepends an old, machine-local benchmark directory.
    os.environ['BENCH_SCRIPTS'] = str(root/'frozen-followup/snapshot/scripts')
    sys.path.insert(0, str(root/'code'))
    spec = importlib.util.spec_from_file_location('run_revision', root/'code/run_revision.py')
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    assert sha(root/'code/run_revision.py') == read(root/'plan.json')['runner_sha256']
    mod.init(root)
    return mod


def bridge(root, reference):
    mod = load_runner(root)
    expected = rows(reference)
    assert len(expected) >= 4
    jobs = {key(j): j for j in read(root/'plan.json')['jobs']}
    checks = []
    for old in expected:
        new = mod.one(jobs[old['key']])
        for field in ('status', 'reads_sha256', 'source_manifest_sha256',
                      'theta_sha256', 'theta_len', 'c_theta', 'w_theta', 'u_t',
                      'f1', 'identity_pct', 'precision', 'recall'):
            assert new.get(field) == old.get(field), (old['key'], field, new.get(field), old.get(field))
        checks.append({'key': old['key'], 'theta_sha256': new['theta_sha256'], 'matched': True})
    modules = {n: {'path': sys.modules[n].__file__, 'sha256': sha(sys.modules[n].__file__)}
               for n in ('common', 'cirr_placement', 'asem_hybrid', 'cirr_recursive')
               if n in sys.modules}
    frozen = root/'frozen-followup/snapshot/scripts'
    for n, info in modules.items():
        assert info['sha256'] == sha(frozen/(n+'.py')), (n, info)
    save(root/'bridge.json', {'status': 'passed', 'checks': checks, 'modules': modules,
                             'python': sys.version, 'host': os.uname().nodename,
                             'reference_sha256': sha(reference)})


def group_members(pgid):
    result = []
    for path in Path('/proc').iterdir():
        if not path.name.isdigit():
            continue
        try:
            parts = (path/'stat').read_text().rsplit(')', 1)[1].split()
            if int(parts[2]) == pgid and parts[0] != 'Z':
                assert path.stat().st_uid == os.getuid()
                result.append(int(path.name))
        except (FileNotFoundError, ProcessLookupError):
            pass
    return result


def split(root, pid):
    status = read(root/'status.json')
    assert status['pid'] == pid and status['stage'] == 'grid'
    assert os.getpgid(pid) == pid and os.getsid(pid) == pid
    cmd = Path(f'/proc/{pid}/cmdline').read_bytes().decode().replace('\0', ' ')
    assert str(root/'code/run_revision.py') in cmd and '--workers 12' in cmd
    dist = root/'distributed-20261102'
    dist.mkdir(exist_ok=False)
    members = group_members(pid)
    os.killpg(pid, signal.SIGSTOP)
    terminated = False
    try:
        time.sleep(.3)
        data = (root/'results.jsonl').read_bytes()
        (dist/'checkpoint-original.jsonl').write_bytes(data)
        prior = rows(dist/'checkpoint-original.jsonl')
        done = {r['key']: r for r in prior}
        assert len(done) == len(prior)
        plan = read(root/'plan.json')
        planned = {key(j): j for j in plan['jobs']}
        assert set(done) <= set(planned)
        todo = [j for k, j in planned.items() if k not in done]
        assert all(j['stage'] == 'grid' for j in todo)
        # Stop only the verified private process group; no host-wide pkill.
        os.killpg(pid, signal.SIGTERM)
        os.killpg(pid, signal.SIGCONT)
        terminated = True
        time.sleep(2)
        if group_members(pid):
            os.killpg(pid, signal.SIGKILL)
            time.sleep(.5)
        assert not group_members(pid), 'old processes still alive'
        lock = (root/'.runner.lock').open('a')
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        assert (root/'results.jsonl').read_bytes() == data
        if data and not data.endswith(b'\n'):
            # Preserve torn bytes in checkpoint-original; only recover terminal line.
            (root/'results.jsonl').write_bytes(data[:data.rfind(b'\n')+1])
        costs = {}
        for r in prior:
            if r['stage'] == 'grid':
                costs.setdefault((r['method'], r['depth']), []).append(r['runtime_s'])
        def cost(j):
            v = costs.get((j['method'], j['depth']))
            return sum(v)/len(v) if v else j['depth']*(3 if j['method']=='ASEM_Hybrid' else 1)
        buckets = {'p8': [], 'i9': []}
        loads = {'p8': 0., 'i9': 0.}
        workers = {'p8': 28, 'i9': 6}
        for j in sorted(todo, key=lambda j: (-cost(j), key(j))):
            node = min(loads, key=lambda n: loads[n]/workers[n])
            buckets[node].append(j); loads[node] += cost(j)
        allkeys = [key(j) for shard in buckets.values() for j in shard]
        assert len(allkeys) == len(set(allkeys)) == len(todo)
        assert set(allkeys).isdisjoint(done)
        for node, jobs in buckets.items():
            p = dict(plan)
            p.update(jobs=jobs, stage_order=['grid'], execution_shard={
                'node': node, 'workers': workers[node], 'original_plan_sha256': sha(root/'plan.json'),
                'checkpoint_sha256': sha(dist/'checkpoint-original.jsonl'),
                'scope': 'Execution-only partition; job definitions and method source unchanged'})
            save(dist/f'plan-{node}.json', p)
        shard = dist/'p8'
        shard.mkdir()
        for name in ('code', 'frozen-followup', 'inputs', 'inputs_manifest.json', 'deps', 'jobs'):
            (shard/name).symlink_to(root/name)
        (shard/'plan.json').write_bytes((dist/'plan-host-p.json').read_bytes())
        receipt = {'time_unix': time.time(), 'original_pid': pid, 'stopped_group_members': members,
                   'checkpoint_rows': len(done), 'remaining': len(todo),
                   'shards': {n: {'jobs': len(v), 'workers': workers[n]} for n,v in buckets.items()},
                   'original_plan_sha256': sha(root/'plan.json'),
                   'runner_sha256': sha(root/'code/run_revision.py'),
                   'checkpoint_sha256': sha(dist/'checkpoint-original.jsonl')}
        save(dist/'transition.json', receipt)
        print(json.dumps(receipt), flush=True)
    finally:
        if not terminated:
            os.killpg(pid, signal.SIGCONT)


def collect(root):
    lock = (root/'.runner.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    dist = root/'distributed-20261102'
    plan = read(root/'plan.json')
    expected = {key(j): j for j in plan['jobs']}
    base = rows(root/'results.jsonl')
    done = {r['key']: r for r in base}
    assert len(done) == len(base)
    owners = {n: {key(j): j for j in read(dist/f'plan-{n}.json')['jobs']} for n in ('p8','i9')}
    assert not set(owners['p8']) & set(owners['i9'])
    with (root/'results.jsonl').open('a') as h:
        while True:
            states = {}
            for node in ('p8','i9'):
                folder = dist/('p8' if node=='p8' else 'i9-mirror')
                count = 0
                for r in rows(folder/'results.jsonl'):
                    assert r['key'] in owners[node], (node, r['key'])
                    assert all(r[k] == v for k,v in owners[node][r['key']].items())
                    assert r['source_manifest_sha256'] == plan['source_manifest_sha256']
                    if r['key'] in done:
                        assert done[r['key']] == r, 'conflicting terminal row'
                    else:
                        if r['status'] == 'completed':
                            artifact = root/'jobs'/r['key']/'theta.fasta.gz'
                            if not artifact.exists():
                                continue
                            with gzip.open(artifact, 'rt') as seq:
                                theta = ''.join(seq.read().splitlines()[1:])
                            assert hashlib.sha256(theta.encode()).hexdigest() == r['theta_sha256']
                        h.write(json.dumps(r)+'\n'); h.flush(); os.fsync(h.fileno())
                        done[r['key']] = r
                    count += 1
                states[node] = {'recorded': count, 'planned': len(owners[node]),
                                'status': read(folder/'status.json') if (folder/'status.json').exists() else None}
            complete = len(done) == len(expected)
            status = {'pid': os.getpid(), 'host': os.uname().nodename,
                      'stage': 'grid_complete' if complete else 'grid',
                      'finished': len(done), 'planned': len(expected), 'updated_unix': time.time(),
                      'errors': sum(r['status']=='error' for r in done.values()), 'shards': states}
            save(root/'status.json', status)
            save(dist/'status.json', status)
            if complete:
                subprocess.run([sys.executable, str(root/'code/accept_revision.py'), '--root', str(root)], check=True)
                return
            time.sleep(15)


def publish(root, destination):
    while True:
        if not all((root/name).exists() for name in ('jobs','results.jsonl','status.json')):
            time.sleep(5)
            continue
        # Freeze the row watermark BEFORE copying artifacts. A live JSONL can
        # advance while rsync runs; publishing that newer log would race files.
        snapshot = root/'publish-snapshot'
        snapshot.mkdir(exist_ok=True)
        data = (root/'results.jsonl').read_bytes()
        (snapshot/'results.jsonl').write_bytes(data[:data.rfind(b'\n')+1])
        (snapshot/'status.json').write_bytes((root/'status.json').read_bytes())
        # Artifacts first, then only rows whose artifacts were already closed.
        try:
            subprocess.run(['rsync', '-a', str(root/'jobs')+'/', destination+'/jobs/'], check=True)
            subprocess.run(['rsync', '-a', str(snapshot/'results.jsonl'), str(snapshot/'status.json'),
                            destination+'/distributed-20261102/i9-mirror/'], check=True)
        except subprocess.CalledProcessError as exc:
            save(root/'publish-status.json', {'time_unix': time.time(), 'sync_error': str(exc)})
            time.sleep(15)
            continue
        status = read(snapshot/'status.json')
        save(root/'publish-status.json', {'time_unix': time.time(), 'finished': status['finished']})
        if status['finished'] == status['planned'] and len(rows(snapshot/'results.jsonl')) == status['planned']:
            return
        time.sleep(15)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('command', choices=['bridge','split','collect','publish'])
    ap.add_argument('--root', type=Path, required=True)
    ap.add_argument('--reference', type=Path)
    ap.add_argument('--pid', type=int)
    ap.add_argument('--destination')
    args = ap.parse_args()
    if args.command == 'bridge': bridge(args.root, args.reference)
    elif args.command == 'split': split(args.root, args.pid)
    elif args.command == 'collect': collect(args.root)
    else: publish(args.root, args.destination)
