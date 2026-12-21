"""Complete only unrecorded ARC keys on another node, preserving the old shard."""
import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def runner(root):
    spec = importlib.util.spec_from_file_location('frozen_full_grid', root / 'code/run_full_grid.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.init(root)
    module.verify(root, 'ARC')
    return module


def initialize(root):
    global MODULE
    MODULE = runner(Path(root))


def one(job):
    return MODULE.one(job)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'run', 'combine'])
    parser.add_argument('--original', type=Path, required=True)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--workers', type=int, default=8)
    parser.add_argument('--recover-invalid-artifacts', action='store_true')
    args = parser.parse_args()
    original, root = args.original, args.root
    if args.action == 'prepare':
        assert not root.exists(), 'Preserve an existing recovery directory'
        module = runner(original)
        plan = json.loads((original / 'plan.json').read_text())
        data = (original / 'results-ARC.jsonl').read_bytes()
        assert data.endswith(b'\n')
        rows = [json.loads(line) for line in data.splitlines()]
        seen = {row['key'] for row in rows}
        assert len(seen) == len(rows)
        jobs = [j for j in plan['jobs'] if j['method'] == 'ARC'][1::2]
        expected = {module.jid(j) for j in jobs}
        assert seen <= expected
        missing = [j for j in jobs if module.jid(j) not in seen]
        invalid = {}
        if args.recover_invalid_artifacts:
            for row in rows:
                work = original / 'jobs' / row['key']
                reasons = []
                log = work / 'method.log'
                if not log.exists() or not log.stat().st_size:
                    reasons.append('missing or empty execution log')
                if row['status'] == 'completed':
                    try:
                        seq = ''.join(gzip.open(work / 'theta.fasta.gz', 'rt').read().splitlines()[1:])
                        if len(seq) != row['theta_len'] or hashlib.sha256(seq.encode()).hexdigest() != row['theta_sha256']:
                            reasons.append('saved output fails recorded length/hash')
                    except (OSError, EOFError):
                        reasons.append('saved output unavailable')
                if reasons:
                    invalid[row['key']] = reasons
            missing.extend(j for j in jobs if module.jid(j) in invalid)
        root.mkdir()
        request = dict(
            plan_sha256=sha(original / 'plan.json'),
            checkpoint_sha256=hashlib.sha256(data).hexdigest(),
            checkpoint_rows=len(rows), logical_shard='i9 odd ARC indices',
            jobs=missing, missing_keys=[module.jid(j) for j in missing],
            partial_workdirs=[module.jid(j) for j in missing
                              if (original / 'jobs' / module.jid(j)).exists()],
            source_policy='Frozen original ARC source/settings/inputs/evaluator; new work directories only',
            invalid_artifact_reasons=invalid,
            created_unix=time.time(),
        )
        write(root / 'completion-request.json', request)
        print(json.dumps(request))
        return

    request = json.loads((root / 'completion-request.json').read_text())
    if args.action == 'combine':
        assert sha(original / 'results-ARC.jsonl') == request['checkpoint_sha256']
        assert sha(original / 'plan.json') == request['plan_sha256']
        old = (original / 'results-ARC.jsonl').read_bytes()
        new = (root / 'completion-results.jsonl').read_bytes()
        assert old.endswith(b'\n') and new.endswith(b'\n')
        rows = [json.loads(line) for line in new.splitlines()]
        assert len(rows) == len(request['missing_keys'])
        assert {r['key'] for r in rows} == set(request['missing_keys'])
        for name in ['plan.json', 'plan-Nucleoveq-MATLAB.json', 'base-jobs.json',
                     'inputs-manifest.json', 'main-input-check.json', 'code', 'inputs',
                     'kernels', 'runtime', 'software', 'tool-bin', 'base',
                     'bridge-acceptance-i9.json', 'bridge-i9.json', 'launch-i9.json',
                     'scheduler-launch-i9.json']:
            path = root / name
            if not path.exists():
                path.symlink_to(original / name)
        retained = []
        for line in old.splitlines():
            row = json.loads(line)
            if row['key'] in request['missing_keys']:
                continue
            retained.append(line)
            (root / 'jobs' / row['key']).symlink_to(original / 'jobs' / row['key'])
        output = root / 'results-ARC.jsonl'
        assert not output.exists()
        output.write_bytes(b'\n'.join(retained) + b'\n' + new)
        write(root / 'status-ARC.json', dict(
            stage='complete', node='i9', method='ARC', finished=10440, planned=10440,
            physical_execution='Retained checkpoint rows plus separately archived P8 completion/artifact recovery',
            updated_unix=time.time(),
        ))
        write(root / 'completion-provenance.json', dict(
            checkpoint_sha256=request['checkpoint_sha256'],
            checkpoint_rows=request['checkpoint_rows'],
            completion_rows=len(rows), completion_results_sha256=sha(root / 'completion-results.jsonl'),
            merged_results_sha256=sha(output), plan_sha256=request['plan_sha256'],
            preserved_partial_workdirs=request['partial_workdirs'],
            invalid_artifact_reasons=request.get('invalid_artifact_reasons', {}),
            policy='Valid recorded keys retained; corrupted-output attempts archived at original paths; all replacements chosen by artifact integrity, never scores',
        ))
        print(json.dumps(dict(rows=len(retained) + len(rows), results_sha256=sha(output))))
        return
    lock = (root / 'completion.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    assert sha(original / 'plan.json') == request['plan_sha256']
    for name in ['plan.json', 'plan-Nucleoveq-MATLAB.json', 'base-jobs.json',
                 'inputs-manifest.json', 'main-input-check.json', 'code', 'inputs',
                 'kernels', 'runtime', 'software', 'tool-bin', 'base']:
        path = root / name
        if not path.exists():
            path.symlink_to(original / name)
    module = runner(root)
    plan = json.loads((root / 'plan.json').read_text())
    allowed = {module.jid(j): j for j in [j for j in plan['jobs'] if j['method'] == 'ARC'][1::2]}
    assert set(request['missing_keys']) == {module.jid(j) for j in request['jobs']}
    assert all(allowed[module.jid(j)] == j for j in request['jobs'])
    path = root / 'completion-results.jsonl'
    rows = []
    if path.exists():
        data = path.read_bytes()
        assert not data or data.endswith(b'\n')
        rows = [json.loads(line) for line in data.splitlines()]
    seen = {r['key'] for r in rows}
    assert len(seen) == len(rows) and seen <= set(request['missing_keys'])

    def status():
        write(root / 'completion-status.json', dict(
            stage='complete' if len(rows) == len(request['jobs']) else 'running',
            pid=os.getpid(), finished=len(rows), planned=len(request['jobs']),
            statuses=dict(collections.Counter(r['status'] for r in rows)),
            updated_unix=time.time(), request_sha256=sha(root / 'completion-request.json'),
        ))

    status()
    with path.open('a') as out, ProcessPoolExecutor(
        max_workers=args.workers, initializer=initialize, initargs=(str(root),)
    ) as pool:
        futures = [pool.submit(one, j) for j in request['jobs'] if module.jid(j) not in seen]
        for future in as_completed(futures):
            row = future.result()
            assert row['key'] in request['missing_keys'] and row['key'] not in seen
            out.write(json.dumps(row) + '\n')
            out.flush()
            os.fsync(out.fileno())
            rows.append(row)
            seen.add(row['key'])
            status()
    assert sha(original / 'plan.json') == request['plan_sha256']


if __name__ == '__main__':
    main()
