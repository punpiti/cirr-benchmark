"""Run the published Trinity-plus-Nucleoveq pipeline on the accepted main grid.

The experiment reuses immutable prepared input files from the accepted
standalone-Nucleoveq run. It never changes or replaces an accepted outcome.
"""
import os
for name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS',
             'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import fcntl
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import platform
import random
import signal
import subprocess
import time

OLD = Path('/home/benchmark/research-work/main-grid-recovery-20261103')
COMPARATORS = Path('/home/benchmark/research-work/comparators-20261103')
TRINITY_ENV = Path('/home/benchmark/.local/share/mamba/envs/trinity240')
MATLAB = COMPARATORS / 'runtime/matlab/R2026b/bin/matlab'
NUCLEOVEQ = COMPARATORS / 'software/nucleoveq'
KERNEL = COMPARATORS / 'kernels/matlab'
M = {}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def jid(row):
    return hashlib.sha256(json.dumps(row, sort_keys=True).encode()).hexdigest()[:24]


def write(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, indent=2) + '\n')
    tmp.replace(path)


def init(root):
    root = Path(root)
    spec = importlib.util.spec_from_file_location('accepted_full_grid', OLD / 'code/run_full_grid.py')
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.init(OLD)
    M.update(root=root, accepted=module, common=module.M['common'], fu=module.M['fu'])


def source_job(base):
    return dict(base, stage='main_grid_addition', method='Nucleoveq',
                profile='main_forward', orientation='forward')


def command(args, cwd, log, env, timeout):
    with log.open('ab') as handle:
        proc = subprocess.Popen(args, cwd=cwd, stdout=handle, stderr=handle,
                                env=env, start_new_session=True)
        try:
            return proc.wait(timeout=timeout)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid, signal.SIGTERM)
            try:
                proc.wait(timeout=10)
            except subprocess.TimeoutExpired:
                os.killpg(proc.pid, signal.SIGKILL)
                proc.wait()
            raise TimeoutError(f'external method exceeded {timeout} seconds')


def read_fasta(path):
    records = []
    name = None
    seq = []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if name is not None:
                records.append((name, ''.join(seq).upper()))
            name, seq = line[1:], []
        else:
            seq.append(line.strip())
    if name is not None:
        records.append((name, ''.join(seq).upper()))
    return [(name, seq) for name, seq in records if seq]


def make_plan(root):
    init(root)
    path = root / 'plan.json'
    if path.exists():
        raise SystemExit('Existing frozen plan retained')
    base = json.loads((OLD / 'base-jobs.json').read_text())
    assert len(base) == 20880
    old_plan = json.loads((OLD / 'plan.json').read_text())
    files = [Path(__file__), Path(__file__).with_name('nucleoveq_contigs_job.m'),
             OLD / 'base-jobs.json', OLD / 'plan.json',
             TRINITY_ENV / 'bin/Trinity', KERNEL / 'DTWave.mexa64']
    env_export = subprocess.check_output(
        ['/home/benchmark/.local/bin/micromamba', 'list', '-n', 'trinity240', '--explicit'],
        text=True)
    jobs = [dict(row, method='Nucleoveq-Trinity') for row in base]
    plan = {
        'created_unix': time.time(),
        'jobs': jobs,
        'source_sha256': {str(p): sha(p) for p in files},
        'old_plan_sha256': sha(OLD / 'plan.json'),
        'accepted_standalone_results_sha256': sha(OLD / 'results-Nucleoveq.jsonl'),
        'trinity_environment_explicit': env_export.splitlines(),
        'trinity_environment_export_sha256': hashlib.sha256(env_export.encode()).hexdigest(),
        'nucleoveq_commit': subprocess.check_output(
            ['git', '-C', str(NUCLEOVEQ), 'rev-parse', 'HEAD'], text=True).strip(),
        'pipeline': {
            'Trinity': '2.4.0; single-end FASTA; KMER_SIZE=17; min_contig_length=100; other upstream defaults',
            'Nucleoveq': old_plan['Nucleoveq'],
            'handoff': 'all nonempty Trinity contigs; synthetic Phred40; stable seeded contig permutation',
            'selection': 'single learned sequence; target truth unavailable to Trinity and Nucleoveq',
        },
        'timeout_seconds': 3600,
        'scope': ('Published de-novo-plus-learning comparator adapted to the exact accepted '
                  '870-pair error-free forward-read main grid. Every terminal outcome is retained. '
                  'No replacement retry or target-guided output selection.'),
    }
    assert len({jid(row) for row in jobs}) == len(jobs)
    write(path, plan)
    print(json.dumps({'jobs': len(jobs), 'plan_sha256': sha(path)}))


def verify(root):
    plan = json.loads((root / 'plan.json').read_text())
    assert sha(OLD / 'plan.json') == plan['old_plan_sha256']
    assert sha(OLD / 'results-Nucleoveq.jsonl') == plan['accepted_standalone_results_sha256']
    for name, digest in plan['source_sha256'].items():
        assert sha(name) == digest, name
    return plan


def run_one(job, bridge=False):
    root = M['root']
    plan = verify(root)
    key = jid(job)
    work = root / ('bridge' if bridge else 'jobs') / key
    work.mkdir(parents=True, exist_ok=True)
    if (work / 'result.json').exists():
        return json.loads((work / 'result.json').read_text())

    base = {k: job[k] for k in ('reference', 'target', 'depth', 'replicate', 'divergence')}
    old_key = jid(source_job(base))
    source = OLD / 'jobs-Nucleoveq-MATLAB' / old_key
    assert (source / 'result.json').exists()
    old = json.loads((source / 'result.json').read_text())
    assert all(old[k] == base[k] for k in base)
    for name in ('reference.fa', 'reads.fa'):
        (work / name).symlink_to(source / name)

    row = dict(job, key=key, source_input_key=old_key, host=platform.node(),
               plan_sha256=sha(root / 'plan.json'), reads_sha256=old['reads_sha256'],
               reference_sha256=old['reference_sha256'], n_reads=old['n_reads'])
    env = dict(os.environ)
    env['PATH'] = str(TRINITY_ENV / 'bin') + os.pathsep + env.get('PATH', '')
    start = time.monotonic()
    row['start_unix'] = time.time()
    metrics = ['f1', 'identity_pct', 'precision', 'recall', 'c_theta', 'w_theta', 'u_t']
    try:
        trinity_out = work / 'trinity'
        trinity_args = [str(TRINITY_ENV / 'bin/Trinity'), '--seqType', 'fa',
                        '--single', str(work / 'reads.fa'), '--max_memory', '2G',
                        '--CPU', '1', '--KMER_SIZE', '17', '--min_contig_length', '100',
                        '--output', str(trinity_out)]
        rc = command(trinity_args, work, work / 'trinity.log', env, plan['timeout_seconds'])
        if rc:
            raise RuntimeError(f'Trinity exit {rc}')
        trinity_fasta = trinity_out / 'Trinity.fasta'
        contigs = read_fasta(trinity_fasta) if trinity_fasta.exists() else []
        row['contig_count'] = len(contigs)
        row['contig_lengths'] = [len(seq) for _, seq in contigs]
        if not contigs:
            row['status'] = 'no_output'
        else:
            (work / 'Trinity.fasta').symlink_to(trinity_fasta)
            order = list(range(1, len(contigs) + 1))
            random.Random(M['common'].stable_seed(job['target'], job['depth'],
                          job['replicate'], 'Nucleoveq-Trinity-order')).shuffle(order)
            (work / 'contig_order.txt').write_text(' '.join(map(str, order)))
            q = lambda value: str(value).replace("'", "''")
            expression = (f"addpath('{q(root / 'code')}');"
                          f"nucleoveq_contigs_job('{q(NUCLEOVEQ)}','{q(KERNEL)}','{q(work)}');")
            matlab_args = [str(MATLAB), '-licmode', 'onlinelicensing', '-nodisplay',
                           '-singleCompThread', '-batch', expression]
            matlab_env = dict(env, MATLAB_PREFDIR=str(work / 'preferences'))
            rc = command(matlab_args, work, work / 'nucleoveq.log', matlab_env,
                         plan['timeout_seconds'])
            if rc:
                raise RuntimeError(f'MATLAB/Nucleoveq exit {rc}')
            records = read_fasta(work / 'nucleoveq.fasta')
            if not records:
                row['status'] = 'no_output'
            else:
                header, theta = max(records, key=lambda item: len(item[1]))
                row.update(status='completed', selected_header=header, theta_len=len(theta),
                           theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
                with gzip.open(work / 'theta.fasta.gz', 'wt') as handle:
                    handle.write('>theta\n' + theta + '\n')
                row.update(M['common'].evaluate_theta_vs_target(
                    theta, M['fu'].seq(job['target']), normalize_strand=True,
                    normalize_circular_origin=True))
            row['trinity_command'] = trinity_args
    except TimeoutError as error:
        row.update(status='timeout', error=str(error))
    except Exception as error:
        row.update(status='error', error=repr(error))
    row['runtime_s'] = time.monotonic() - start
    row['finished_unix'] = time.time()
    if row['status'] != 'completed':
        row.update({name: None for name in metrics})
    write(work / 'result.json', row)
    return row


def run(root, workers, bridge):
    init(root)
    plan = verify(root)
    if bridge:
        selected = [plan['jobs'][0], plan['jobs'][-1]]
        rows = [run_one(row, True) for row in selected]
        write(root / 'bridge.json', rows)
        print(json.dumps(rows))
        return
    lock = (root / 'runner.lock').open('a')
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    result_path = root / 'results.jsonl'
    seen = {}
    if result_path.exists():
        data = result_path.read_bytes()
        assert not data or data.endswith(b'\n'), 'Torn tail retained; recover explicitly'
        for line in data.splitlines():
            row = json.loads(line)
            assert row['key'] not in seen
            seen[row['key']] = row
    expected = {jid(row) for row in plan['jobs']}
    assert set(seen) <= expected

    def status(stage='running'):
        write(root / 'status.json', dict(stage=stage, pid=os.getpid(), host=platform.node(),
              finished=len(seen), planned=len(expected), statuses=Counter(
                  row['status'] for row in seen.values()), updated_unix=time.time()))

    status()
    with result_path.open('a') as output, ProcessPoolExecutor(
            max_workers=workers, initializer=init, initargs=(str(root),)) as pool:
        futures = [pool.submit(run_one, row) for row in plan['jobs'] if jid(row) not in seen]
        for future in as_completed(futures):
            row = future.result()
            output.write(json.dumps(row) + '\n')
            output.flush()
            os.fsync(output.fileno())
            seen[row['key']] = row
            status()
    status('complete')


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('action', choices=['plan', 'bridge', 'run'])
    parser.add_argument('--workers', type=int, default=1)
    args = parser.parse_args()
    if args.action == 'plan':
        make_plan(args.root)
    else:
        run(args.root, args.workers, args.action == 'bridge')


if __name__ == '__main__':
    main()
