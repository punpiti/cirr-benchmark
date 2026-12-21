"""Bounded, checkpointed recovery for Trinity-plus-Nucleoveq on P8.

The original frozen execution remains immutable.  Completed scientific rows
are retained; logged MathWorks-service failures are attempts, not outcomes.
Each wave runs Trinity as needed, then uses short MATLAB batches whose jobs
write atomic receipts individually.  Lower-attempt jobs run first, naturally
leaving failed or interrupted work for bounded collection passes.
"""
import argparse
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
import fcntl
import gzip
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import time


INFRASTRUCTURE = (
    'Unable to communicate with required MathWorks services',
    'Unable to access services required to run MATLAB',
    'Licensing Error', 'Sign-in failed', 'Unable to find a license',
    'MATLAB license unavailable', 'error 5001',
)
METRICS = ('f1', 'identity_pct', 'precision', 'recall', 'c_theta', 'w_theta', 'u_t')
M = {}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def append(path, value):
    with Path(path).open('a') as output:
        output.write(json.dumps(value) + '\n')
        output.flush()
        os.fsync(output.fileno())


def load_frozen(original):
    specification = importlib.util.spec_from_file_location(
        'frozen_trinity_grid', Path(original) / 'code/run_full_grid.py')
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    module.init(Path(original))
    plan = module.verify(Path(original))
    return module, plan


def initialize(original, recovery):
    module, plan = load_frozen(original)
    M.update(original=Path(original), recovery=Path(recovery), module=module, plan=plan)


def source_work(job):
    module = M['module']
    base = {key: job[key] for key in ('reference', 'target', 'depth', 'replicate', 'divergence')}
    old_key = module.jid(module.source_job(base))
    return old_key, module.OLD / 'jobs-Nucleoveq-MATLAB' / old_key


def base_row(job):
    module = M['module']
    old_key, source = source_work(job)
    old = json.loads((source / 'result.json').read_text())
    row = dict(job, key=module.jid(job), source_input_key=old_key,
               host=os.uname().nodename, plan_sha256=sha(M['original'] / 'plan.json'),
               reads_sha256=old['reads_sha256'], reference_sha256=old['reference_sha256'],
               n_reads=old['n_reads'])
    return row, source


def prepare(original, recovery, operations):
    original, recovery, operations = map(Path, (original, recovery, operations))
    assert not recovery.exists(), 'Recovery root already exists; never overwrite it'
    module, plan = load_frozen(original)
    data = (original / 'results.jsonl').read_bytes()
    assert data.endswith(b'\n')
    rows = [json.loads(line) for line in data.splitlines()]
    assert len(rows) == len({row['key'] for row in rows})
    expected = {module.jid(job) for job in plan['jobs']}
    assert {row['key'] for row in rows} <= expected
    completed, infrastructure = [], []
    for row in rows:
        work = original / 'jobs' / row['key']
        if row['status'] == 'completed':
            with gzip.open(work / 'theta.fasta.gz', 'rt') as source:
                theta = ''.join(source.read().splitlines()[1:])
            assert hashlib.sha256(theta.encode()).hexdigest() == row['theta_sha256']
            completed.append(row)
            continue
        log = (work / 'nucleoveq.log').read_text(errors='replace')
        assert row['status'] == 'error' and any(term in log for term in INFRASTRUCTURE), row['key']
        assert (work / 'Trinity.fasta').exists() and row.get('contig_count', 0) > 0
        infrastructure.append(row)

    recovery.mkdir()
    (recovery / 'ops').mkdir()
    (recovery / 'jobs').mkdir()
    (recovery / 'waves').mkdir()
    (recovery / 'attempts').mkdir()
    for name in ('run_batched_recovery.py', 'nucleoveq_contigs_batch.m',
                 'nucleoveq_contigs_job.m'):
        shutil.copy2(operations / name, recovery / 'ops' / name)
    with (recovery / 'results.jsonl').open('x') as output:
        for row in completed:
            output.write(json.dumps(row) + '\n')
    for row in infrastructure:
        old_work = original / 'jobs' / row['key']
        work = recovery / 'jobs' / row['key']
        work.mkdir()
        for name in ('reference.fa', 'reads.fa', 'Trinity.fasta', 'contig_order.txt'):
            (work / name).symlink_to((old_work / name).resolve())
        marker = dict(key=row['key'], status='ready', origin='retained_original_trinity',
                      contig_count=row['contig_count'], contig_lengths=row['contig_lengths'],
                      trinity_fasta_sha256=sha(old_work / 'Trinity.fasta'))
        write(work / 'trinity.json', marker)
        append(recovery / 'attempts.jsonl', dict(
            key=row['key'], phase='matlab', status='infrastructure_error', attempt=1,
            source='original_execution', log_sha256=sha(old_work / 'nucleoveq.log'),
            unix=time.time()))
    receipt = dict(
        original_root=str(original), original_plan_sha256=sha(original / 'plan.json'),
        original_results_sha256=hashlib.sha256(data).hexdigest(),
        original_rows=len(rows), retained_completed=len(completed),
        infrastructure_attempts=len(infrastructure), planned=len(plan['jobs']),
        batch_policy=dict(wave_jobs='matlab_processes * matlab_batch_jobs',
                          matlab_batch_jobs=25, matlab_processes='adaptive 16..28',
                          checkpoint='atomic per-job receipt plus fsync aggregate row',
                          scoring='independent process pool after each MATLAB wave',
                          scheduling='fewest attempts first; leftovers after fresh work',
                          max_attempts_per_key=3),
        operations_sha256={name: sha(recovery / 'ops' / name) for name in (
            'run_batched_recovery.py', 'nucleoveq_contigs_batch.m',
            'nucleoveq_contigs_job.m')},
        created_unix=time.time())
    write(recovery / 'recovery-plan.json', receipt)
    status(recovery, 'prepared')
    return receipt


def verify_recovery(recovery):
    recovery = Path(recovery)
    receipt = json.loads((recovery / 'recovery-plan.json').read_text())
    original = Path(receipt['original_root'])
    assert sha(original / 'plan.json') == receipt['original_plan_sha256']
    assert sha(original / 'results.jsonl') == receipt['original_results_sha256']
    for name, digest in receipt['operations_sha256'].items():
        assert sha(recovery / 'ops' / name) == digest
    initialize(original, recovery)
    return receipt


def load_rows(recovery):
    data = (Path(recovery) / 'results.jsonl').read_bytes()
    assert not data or data.endswith(b'\n')
    rows = [json.loads(line) for line in data.splitlines()]
    assert len(rows) == len({row['key'] for row in rows})
    return {row['key']: row for row in rows}


def attempt_counts(recovery):
    counts = Counter()
    path = Path(recovery) / 'attempts.jsonl'
    if path.exists():
        for line in path.read_text().splitlines():
            row = json.loads(line)
            if row['status'] != 'completed':
                counts[row['key']] += 1
    return counts


def status(recovery, stage, **extra):
    recovery = Path(recovery)
    plan_path = recovery / 'recovery-plan.json'
    planned = json.loads(plan_path.read_text())['planned'] if plan_path.exists() else 20880
    rows = load_rows(recovery) if (recovery / 'results.jsonl').exists() else {}
    value = dict(stage=stage, pid=os.getpid(), finished=len(rows), planned=planned,
                 statuses=dict(Counter(row['status'] for row in rows.values())),
                 remaining=planned-len(rows), updated_unix=time.time(), **extra)
    write(recovery / 'status.json', value)


def ensure_links(work, source):
    work.mkdir(parents=True, exist_ok=True)
    for name in ('reference.fa', 'reads.fa'):
        destination = work / name
        if not destination.exists():
            destination.symlink_to(source / name)


def trinity_one(job):
    module, recovery, plan = M['module'], M['recovery'], M['plan']
    key = module.jid(job)
    work = recovery / 'jobs' / key
    row, source = base_row(job)
    ensure_links(work, source)
    marker = work / 'trinity.json'
    if marker.exists():
        return json.loads(marker.read_text())
    environment = dict(os.environ)
    environment['PATH'] = str(module.TRINITY_ENV / 'bin') + os.pathsep + environment.get('PATH', '')
    output = work / 'trinity'
    args = [str(module.TRINITY_ENV / 'bin/Trinity'), '--seqType', 'fa', '--single',
            str(work / 'reads.fa'), '--max_memory', '2G', '--CPU', '1', '--KMER_SIZE',
            '17', '--min_contig_length', '100', '--output', str(output)]
    started = time.time()
    try:
        rc = module.command(args, work, work / 'trinity.log', environment,
                            plan['timeout_seconds'])
        if rc:
            raise RuntimeError(f'Trinity exit {rc}')
        fasta = output / 'Trinity.fasta'
        contigs = module.read_fasta(fasta) if fasta.exists() else []
        value = dict(key=key, status='ready' if contigs else 'no_output',
                     origin='batched_recovery', contig_count=len(contigs),
                     contig_lengths=[len(sequence) for _, sequence in contigs],
                     runtime_s=time.time()-started, trinity_command=args)
        if contigs:
            (work / 'Trinity.fasta').symlink_to(fasta)
            order = list(range(1, len(contigs)+1))
            module.random.Random(module.M['common'].stable_seed(
                job['target'], job['depth'], job['replicate'],
                'Nucleoveq-Trinity-order')).shuffle(order)
            (work / 'contig_order.txt').write_text(' '.join(map(str, order)))
            value['trinity_fasta_sha256'] = sha(fasta)
    except Exception as failure:
        value = dict(key=key, status='error', origin='batched_recovery',
                     error=repr(failure), runtime_s=time.time()-started)
    write(marker, value)
    return value


def service_health():
    services = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / 'cmdline').read_bytes()
            if b'/MathWorksServiceHost\x00service\x00' not in command:
                continue
            fields = dict(line.split(':', 1) for line in
                          (entry / 'status').read_text().splitlines() if ':' in line)
            services.append(dict(pid=int(entry.name), threads=int(fields['Threads']),
                                 rss_kib=int(fields['VmRSS'].split()[0])))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    # No ServiceHost before the first licensed MATLAB startup is healthy.
    return dict(ok=not services or all(item['threads'] < 512 for item in services),
                services=services, unix=time.time())


def reset_service(recovery):
    own_matlab = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            if entry.stat().st_uid == os.getuid() and (entry / 'comm').read_text().strip() == 'MATLAB':
                own_matlab.append(int(entry.name))
        except (FileNotFoundError, PermissionError):
            continue
    if own_matlab:
        raise RuntimeError(f'Refusing ServiceHost reset while MATLAB remains: {own_matlab}')
    stopped = []
    for item in service_health()['services']:
        try:
            os.kill(item['pid'], signal.SIGTERM)
            stopped.append(item['pid'])
        except ProcessLookupError:
            pass
    time.sleep(5)
    append(Path(recovery) / 'events.jsonl', dict(
        event='service_reset_between_waves', pids=stopped, unix=time.time()))


def run_matlab_batch(recovery, wave, number, jobs):
    recovery = Path(recovery)
    module = M['module']
    directory = recovery / 'waves' / wave
    manifest = directory / f'batch-{number:03d}.json'
    payload = dict(code=str(recovery / 'ops'), source=str(module.NUCLEOVEQ),
                   kernel=str(module.KERNEL), jobs=[dict(
                       key=module.jid(job), work=str(recovery / 'jobs' / module.jid(job)))
                       for job in jobs])
    write(manifest, payload)
    quote = lambda value: str(value).replace("'", "''")
    expression = (f"addpath('{quote(recovery / 'ops')}','-begin');"
                  f"nucleoveq_contigs_batch('{quote(manifest)}');")
    log = directory / f'batch-{number:03d}.log'
    environment = dict(os.environ, MATLAB_PREFDIR=str(directory / f'preferences-{number:03d}'))
    timed_out = False
    with log.open('ab') as output:
        try:
            process = subprocess.run(
                [str(module.MATLAB), '-licmode', 'onlinelicensing', '-nodisplay',
                 '-singleCompThread', '-batch', expression], stdout=output, stderr=output,
                env=environment, timeout=900)
            returncode = process.returncode
        except subprocess.TimeoutExpired:
            timed_out = True
            returncode = 124
    return dict(number=number, returncode=returncode, timed_out=timed_out,
                jobs=jobs, log=log)


def finalize_matlab(job, marker, receipt):
    module, recovery = M['module'], M['recovery']
    key = module.jid(job)
    work = recovery / 'jobs' / key
    row, _ = base_row(job)
    row.update(contig_count=marker['contig_count'], contig_lengths=marker['contig_lengths'],
               start_unix=receipt.get('started_unix'), finished_unix=receipt.get('finished_unix'))
    records = module.read_fasta(work / 'nucleoveq.fasta')
    if not records:
        row['status'] = 'no_output'
    else:
        header, theta = max(records, key=lambda item: len(item[1]))
        row.update(status='completed', selected_header=header, theta_len=len(theta),
                   theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
        with gzip.open(work / 'theta.fasta.gz', 'wt') as output:
            output.write('>theta\n' + theta + '\n')
        row.update(module.M['common'].evaluate_theta_vs_target(
            theta, module.M['fu'].seq(job['target']), normalize_strand=True,
            normalize_circular_origin=True))
    row['runtime_s'] = ((row['finished_unix']-row['start_unix'])
                        if row.get('start_unix') and row.get('finished_unix') else None)
    if row['status'] != 'completed':
        row.update({name: None for name in METRICS})
    write(work / 'result.json', row)
    return row


def terminal_trinity(job, marker):
    row, _ = base_row(job)
    row.update(status=marker['status'], error=marker.get('error'),
               contig_count=marker.get('contig_count', 0),
               contig_lengths=marker.get('contig_lengths', []),
               runtime_s=marker.get('runtime_s'))
    row.update({name: None for name in METRICS})
    return row


def one_wave(recovery, wave_jobs, matlab_batch_jobs, matlab_processes,
             trinity_workers, score_workers):
    recovery = Path(recovery)
    receipt = verify_recovery(recovery)
    rows = load_rows(recovery)
    attempts = attempt_counts(recovery)
    jobs = [(index, job) for index, job in enumerate(M['plan']['jobs'])
            if M['module'].jid(job) not in rows and attempts[M['module'].jid(job)] <
            receipt['batch_policy']['max_attempts_per_key']]
    jobs.sort(key=lambda item: (attempts[M['module'].jid(item[1])], item[0]))
    selected = [job for _, job in jobs[:wave_jobs]]
    if not selected:
        status(recovery, 'complete' if len(rows) == receipt['planned'] else 'needs_review',
               exhausted_attempt_keys=receipt['planned']-len(rows))
        return dict(progressed=False, infrastructure_failure=False)
    wave = f"wave-{int(time.time())}-{len(rows):05d}"
    (recovery / 'waves' / wave).mkdir()
    status(recovery, 'trinity', wave=wave, selected=len(selected))
    markers = {}
    with ProcessPoolExecutor(max_workers=trinity_workers, initializer=initialize,
                             initargs=(M['original'], recovery)) as pool:
        pending = {pool.submit(trinity_one, job): job for job in selected}
        for future in as_completed(pending):
            job = pending[future]
            markers[M['module'].jid(job)] = future.result()
    with (recovery / 'results.jsonl').open('a') as output:
        for job in selected:
            key = M['module'].jid(job)
            marker = markers[key]
            if marker['status'] == 'ready':
                continue
            row = terminal_trinity(job, marker)
            output.write(json.dumps(row) + '\n'); output.flush(); os.fsync(output.fileno())
            rows[key] = row
    ready = [job for job in selected if markers[M['module'].jid(job)]['status'] == 'ready']
    chunks = [ready[index:index+matlab_batch_jobs]
              for index in range(0, len(ready), matlab_batch_jobs)]
    status(recovery, 'matlab', wave=wave, selected=len(selected), batches=len(chunks))
    results = []
    with ThreadPoolExecutor(max_workers=matlab_processes) as pool:
        pending = {pool.submit(run_matlab_batch, recovery, wave, number, chunk): number
                   for number, chunk in enumerate(chunks)}
        for future in as_completed(pending):
            results.append(future.result())
    infrastructure_failure = False
    scientific_failure = None
    score_jobs = []
    for batch in results:
        log_text = batch['log'].read_text(errors='replace')
        for job in batch['jobs']:
            key = M['module'].jid(job)
            work = recovery / 'jobs' / key
            response_path = work / 'matlab-receipt.json'
            if not response_path.exists():
                category = ('infrastructure_error' if any(term in log_text for term in INFRASTRUCTURE)
                            else 'batch_interrupted')
                append(recovery / 'attempts.jsonl', dict(
                    key=key, phase='matlab', status=category,
                    attempt=attempts[key]+1, wave=wave, batch=batch['number'],
                    batch_returncode=batch['returncode'], log_sha256=sha(batch['log']),
                    unix=time.time()))
                infrastructure_failure = True
                continue
            response = json.loads(response_path.read_text())
            if not response['ok']:
                error = response.get('error', '')
                append(recovery / 'attempts.jsonl', dict(
                    key=key, phase='matlab', status='infrastructure_error' if
                    any(term in error for term in INFRASTRUCTURE) else 'scientific_error',
                    attempt=attempts[key]+1, wave=wave, error=error, unix=time.time()))
                if any(term in error for term in INFRASTRUCTURE):
                    infrastructure_failure = True
                else:
                    scientific_failure = f'{key}: {error[:300]}'
                response_path.rename(recovery / 'attempts' / f'{key}-{int(time.time())}.json')
                continue
            score_jobs.append((job, markers[key], response))
    status(recovery, 'scoring', wave=wave, selected=len(selected),
           scoring=len(score_jobs), score_workers=score_workers)
    with ProcessPoolExecutor(max_workers=score_workers, initializer=initialize,
                             initargs=(M['original'], recovery)) as pool, \
            (recovery / 'results.jsonl').open('a') as output:
        pending = {pool.submit(finalize_matlab, job, marker, response): job
                   for job, marker, response in score_jobs}
        for future in as_completed(pending):
                job = pending[future]
                key = M['module'].jid(job)
                work = recovery / 'jobs' / key
                row = future.result()
                output.write(json.dumps(row) + '\n'); output.flush(); os.fsync(output.fileno())
                rows[key] = row
                append(recovery / 'attempts.jsonl', dict(
                    key=key, phase='matlab', status='completed', wave=wave,
                    result_sha256=sha(work / 'result.json'), unix=time.time()))
    status(recovery, 'wave_complete', wave=wave, infrastructure_failure=infrastructure_failure,
           scientific_failure=scientific_failure, service=service_health())
    if scientific_failure:
        raise RuntimeError(f'Non-infrastructure MATLAB failure needs review: {scientific_failure}')
    return dict(progressed=True, infrastructure_failure=infrastructure_failure)


def loop(recovery, args):
    recovery = Path(recovery)
    with (recovery / 'runner.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller_path = recovery / 'controller.json'
        affinity_ceiling = max(1, len(os.sched_getaffinity(0))-4)
        maximum = min(args.max_matlab_processes, affinity_ceiling)
        controller = (json.loads(controller_path.read_text()) if controller_path.exists()
                      else dict(matlab_processes=min(args.matlab_processes, maximum),
                                success_streak=0, waves=0))
        waves = 0
        while True:
            verify_recovery(recovery)
            health = service_health()
            if not health['ok']:
                status(recovery, 'resetting_service_between_waves', service=health)
                reset_service(recovery)
                time.sleep(10)
            workers = min(controller['matlab_processes'], maximum)
            wave_jobs = args.wave_jobs or workers * args.matlab_batch_jobs
            outcome = one_wave(recovery, wave_jobs, args.matlab_batch_jobs,
                               workers, min(args.trinity_workers, affinity_ceiling),
                               min(args.score_workers, affinity_ceiling))
            if not outcome['progressed']:
                break
            waves += 1
            controller['waves'] += 1
            if outcome['infrastructure_failure']:
                controller['matlab_processes'] = max(1, workers // 2)
                controller['success_streak'] = 0
            else:
                controller['success_streak'] += 1
                if controller['success_streak'] >= 2 and workers < maximum:
                    controller['matlab_processes'] = min(maximum, workers + args.growth_step)
                    controller['success_streak'] = 0
            controller['updated_unix'] = time.time()
            write(controller_path, controller)
            if args.max_waves and waves >= args.max_waves:
                status(recovery, 'bounded_run_complete', waves=waves,
                       controller=controller)
                break


def main():
    parser = argparse.ArgumentParser()
    subparsers = parser.add_subparsers(dest='action', required=True)
    prepare_parser = subparsers.add_parser('prepare')
    prepare_parser.add_argument('--original', type=Path, required=True)
    prepare_parser.add_argument('--recovery', type=Path, required=True)
    prepare_parser.add_argument('--operations', type=Path, required=True)
    run_parser = subparsers.add_parser('run')
    run_parser.add_argument('--recovery', type=Path, required=True)
    run_parser.add_argument('--wave-jobs', type=int, default=0,
                            help='Jobs per wave; zero derives it from processes times batch size')
    run_parser.add_argument('--matlab-batch-jobs', type=int, default=25)
    run_parser.add_argument('--matlab-processes', type=int, default=16)
    run_parser.add_argument('--max-matlab-processes', type=int, default=28)
    run_parser.add_argument('--growth-step', type=int, default=4)
    run_parser.add_argument('--trinity-workers', type=int, default=28)
    run_parser.add_argument('--score-workers', type=int, default=28)
    run_parser.add_argument('--max-waves', type=int, default=0,
                            help='Stop cleanly after this many waves; zero runs to completion')
    arguments = parser.parse_args()
    if arguments.action == 'prepare':
        print(json.dumps(prepare(arguments.original, arguments.recovery,
                                 arguments.operations), indent=2))
    else:
        loop(arguments.recovery, arguments)


if __name__ == '__main__':
    main()
