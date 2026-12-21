"""Audited infrastructure recovery using unchanged scientific adapters and inputs."""
import argparse
from collections import Counter
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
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
import threading
import time
from urllib.parse import urlparse


INFRASTRUCTURE = (
    'Unable to communicate with required MathWorks services',
    'Unable to access services required to run MATLAB',
    'Licensing Error', 'Sign-in failed', 'Unable to find a license',
    'MATLAB license unavailable',
)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write(path, value):
    temporary = path.with_suffix(path.suffix + '.tmp')
    temporary.write_text(json.dumps(value, indent=2) + '\n')
    temporary.replace(path)


def load_runner(root):
    specification = importlib.util.spec_from_file_location('frozen_full_grid', root / 'code/run_full_grid.py')
    module = importlib.util.module_from_spec(specification)
    specification.loader.exec_module(module)
    module.init(root)
    plan = module.verify(root, 'Nucleoveq')
    original = root.parent / 'comparators-20261103'
    adapter = module.module('frozen_matlab_adapter', original / 'code/run_matlab_nucleoveq.py')
    adapter.P = module.M['p']
    module.M['nuc'] = adapter
    return module, plan


def is_infrastructure(row, log):
    return row['status'] == 'error' and any(term in log for term in INFRASTRUCTURE)


def network_check():
    checks = []
    for host in ['login.mathworks.com', 'signin.mathworks.com', 'services.mathworks.com']:
        result = subprocess.run(
            ['curl', '-sS', '-L', '--max-redirs', '4', '--connect-timeout', '5',
             '--max-time', '12', '-o', '/dev/null', '-w', '%{http_code} %{ssl_verify_result} %{url_effective}',
             'https://' + host], capture_output=True, text=True, timeout=15)
        fields = result.stdout.split()
        destination = urlparse(fields[2]) if len(fields) == 3 else None
        destination_host = destination.hostname if destination else None
        allowed_host = destination_host == 'mathworks.com' or bool(destination_host and destination_host.endswith('.mathworks.com'))
        good = (result.returncode == 0 and len(fields) == 3 and fields[1] == '0'
                and fields[0] in ['200', '204', '301', '302', '303', '401', '403', '404']
                and destination.scheme == 'https' and allowed_host)
        checks.append(dict(host=host, ok=good, returncode=result.returncode,
                           http=fields[0] if fields else None, destination_host=destination_host))
    return dict(ok=all(check['ok'] for check in checks), checks=checks, unix=time.time(),
                scope='Verified TLS/transport and redirect domain only; worker startup separately proves licensed runtime')


def service_health():
    services = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            command = (entry / 'cmdline').read_bytes()
            if b'/MathWorksServiceHost\x00service\x00' not in command:
                continue
            fields = dict(line.split(':', 1) for line in (entry / 'status').read_text().splitlines() if ':' in line)
            services.append(dict(pid=int(entry.name), threads=int(fields['Threads']), rss_kib=int(fields['VmRSS'].split()[0])))
        except (FileNotFoundError, ProcessLookupError, PermissionError):
            continue
    memory = dict(line.split(':', 1) for line in Path('/proc/meminfo').read_text().splitlines())
    available = int(memory['MemAvailable'].split()[0])
    return dict(ok=bool(services) and all(item['threads'] < 1024 for item in services) and available > 8 * 1024**2,
                services=services, available_kib=available, unix=time.time())


def capacity_check():
    before = Path('/proc/stat').read_text().splitlines()[0]
    time.sleep(1)
    after = Path('/proc/stat').read_text().splitlines()[0]
    first = list(map(int, before.split()[1:9]))
    second = list(map(int, after.split()[1:9]))
    differences = [second_value-first_value for first_value, second_value in zip(first, second)]
    memory = dict(line.split(':', 1) for line in Path('/proc/meminfo').read_text().splitlines())
    return dict(affinity_cpus=len(os.sched_getaffinity(0)),
                cpu_busy_pct=100*(1-(differences[3]+differences[4])/sum(differences)),
                available_kib=int(memory['MemAvailable'].split()[0]), unix=time.time())


def prepare(original, root):
    assert not root.exists(), 'Recovery root already exists; never overwrite an attempt'
    assert root.parent == original.parent
    module, plan = load_runner(original)
    assert len([job for job in plan['jobs'] if job['method'] == 'Nucleoveq']) == 20880
    before = sha(original / 'results-Nucleoveq.jsonl')
    data = (original / 'results-Nucleoveq.jsonl').read_bytes()
    assert data.endswith(b'\n')
    rows = [json.loads(line) for line in data.splitlines()]
    assert len(rows) == len({row['key'] for row in rows})
    retained, rerun, unexpected = [], [], []
    for row in rows:
        work = original / 'jobs-Nucleoveq-MATLAB' / row['key']
        log = (work / 'method.log').read_text(errors='replace')
        if is_infrastructure(row, log):
            rerun.append(row['key'])
        elif row['status'] == 'completed':
            sequence = ''.join(gzip.open(work / 'theta.fasta.gz', 'rt').read().splitlines()[1:])
            assert hashlib.sha256(sequence.encode()).hexdigest() == row['theta_sha256']
            retained.append(row)
        else:
            unexpected.append(dict(key=row['key'], status=row['status']))
    assert not unexpected, f'Non-infrastructure outcomes need explicit review: {unexpected[:5]}'
    assert sha(original / 'results-Nucleoveq.jsonl') == before
    root.mkdir()
    for name in ['code', 'plan.json', 'plan-Nucleoveq-MATLAB.json', 'inputs', 'inputs-manifest.json',
                 'main-input-check.json', 'base-jobs.json', 'software', 'kernels', 'runtime', 'tool-bin']:
        if (original / name).exists():
            (root / name).symlink_to(original / name, target_is_directory=(original / name).is_dir())
    (root / 'jobs-Nucleoveq-MATLAB').mkdir()
    with (root / 'results-Nucleoveq.jsonl').open('x') as output:
        for row in retained:
            output.write(json.dumps(row) + '\n')
            (root / 'jobs-Nucleoveq-MATLAB' / row['key']).symlink_to(original / 'jobs-Nucleoveq-MATLAB' / row['key'], target_is_directory=True)
    operations = root / 'ops'
    operations.mkdir()
    for name in ['recover_nucleoveq.py', 'recovery_worker.m']:
        (operations / name).write_bytes(Path(__file__).with_name(name).read_bytes())
    receipt = dict(original_root=str(original), original_results_sha256=before,
                   original_statuses=dict(Counter(row['status'] for row in rows)),
                   retained_completed=len(retained), infrastructure_error_reexecutions=rerun,
                   never_recorded=20880-len(rows), scientific_plan_sha256=sha(original / 'plan.json'),
                   matlab_plan_sha256=sha(original / 'plan-Nucleoveq-MATLAB.json'),
                   operations_sha256={name: sha(operations / name) for name in ['recover_nucleoveq.py', 'recovery_worker.m']},
                   authorization='Author 2026-11-03 explicitly requested rerun with KU internet and MATLAB licensing care',
                   policy='Retain successful original outputs; rerun only logged infrastructure errors and unrecorded keys. Original outcomes immutable. No automatic retries within recovery.',
                   execution='Four persistent single-thread MATLAB sessions; unchanged adapter/MEX/inputs/evaluation; clock ties remain nondeterministic',
                   source_session_state='Each job clears loaded functions/MEX before unchanged adapter call; no scientific RNG/default change',
                   unix=time.time())
    write(root / 'recovery-plan.json', receipt)
    print(json.dumps({key: value for key, value in receipt.items() if key != 'infrastructure_error_reexecutions'}))


class Session:
    def __init__(self, root, number, stop):
        self.root = root
        self.stop = stop
        self.mailbox = root / 'sessions' / f'{int(time.time())}-{number}'
        self.mailbox.mkdir(parents=True)
        self.ready = self.mailbox / 'ready.json'
        self.output = (self.mailbox / 'startup.log').open('w')
        matlab = root / 'runtime/matlab/R2026b/bin/matlab'
        quote = lambda path: str(path).replace("'", "''")
        expression = f"addpath('{quote(root/'ops')}');recovery_worker('{quote(self.mailbox)}','{quote(self.ready)}');"
        environment = dict(os.environ, MATLAB_PREFDIR=str(self.mailbox / 'preferences'))
        self.process = subprocess.Popen([str(matlab), '-licmode', 'onlinelicensing', '-nodisplay',
                                         '-singleCompThread', '-batch', expression], env=environment,
                                        stdin=subprocess.DEVNULL, stdout=self.output, stderr=self.output,
                                        start_new_session=True)

    def wait_ready(self):
        deadline = time.monotonic() + 120
        while not self.ready.exists():
            if self.process.poll() is not None or time.monotonic() > deadline:
                raise RuntimeError(f'MATLAB licensed startup failed; inspect {self.mailbox}/startup.log')
            time.sleep(0.5)
        assert json.loads(self.ready.read_text())['ready']

    def execute(self, args, work, log, environment):
        response = self.mailbox / 'response.json'
        assert not response.exists(), 'Stale worker response requires review'
        write(self.mailbox / 'request.json', dict(key=work.name, expression=args[-1], log=str(log)))
        deadline = time.monotonic() + 3600
        while not response.exists():
            if self.stop.is_set():
                raise RuntimeError('Recovery halted by health supervisor; attempt retained')
            if self.process.poll() is not None:
                raise RuntimeError('Persistent MATLAB process exited; no automatic restart/retry')
            if time.monotonic() > deadline:
                self.stop.set()
                raise TimeoutError('External method exceeded 3600 seconds')
            time.sleep(0.2)
        receipt = json.loads(response.read_text())
        response.unlink()
        assert receipt['key'] == work.name
        return 0 if receipt['ok'] else 1

    def close(self):
        (self.mailbox / 'STOP').touch()
        try:
            self.process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            os.killpg(self.process.pid, signal.SIGTERM)
            try:
                self.process.wait(timeout=5)
            except subprocess.TimeoutExpired:
                os.killpg(self.process.pid, signal.SIGKILL)
                self.process.wait()
        self.output.close()


def run(root, limit):
    with (root / 'recovery.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        run_locked(root, limit)


def run_locked(root, limit):
    frozen = json.loads((root / 'recovery-plan.json').read_text())
    for name, digest in frozen['operations_sha256'].items():
        assert sha(root / 'ops' / name) == digest
    original = Path(frozen['original_root'])
    assert sha(original / 'results-Nucleoveq.jsonl') == frozen['original_results_sha256']
    module, plan = load_runner(root)
    rows = [json.loads(line) for line in (root / 'results-Nucleoveq.jsonl').read_text().splitlines()]
    seen = {row['key']: row for row in rows}
    assert len(seen) == len(rows)
    assert all(row['status'] == 'completed' for row in rows), 'Prior recovery errors require a new audited decision'
    jobs = [job for job in plan['jobs'] if job['method'] == 'Nucleoveq' and module.jid(job) not in seen]
    expected = {module.jid(job) for job in plan['jobs'] if job['method'] == 'Nucleoveq'}
    assert set(seen) <= expected
    if limit:
        jobs = jobs[:limit]
    stop = threading.Event()
    local = threading.local()
    sessions = []
    status_path = root / 'recovery-status.json'
    started = time.time()
    health = {}
    network = {}

    def status(stage, **extra):
        write(status_path, dict(stage=stage, pid=os.getpid(), started_unix=started,
                               updated_unix=time.time(), finished=len(seen), planned=20880,
                               statuses=dict(Counter(row['status'] for row in seen.values())),
                               new_results=len(seen)-len(rows), workers=4, health=health,
                               network=network, **extra))

    def command(*args):
        return local.session.execute(*args)

    def execute(session, job):
        local.session = session
        try:
            return module.one(job)
        except BaseException:
            stop.set()
            raise

    module.M['p'].command = command
    pending = {}
    halted = False
    try:
        status('checking_network')
        network = network_check()
        write(root / 'network-preflight.json', network)
        assert network['ok'], 'KU internet/TLS/redirect preflight failed; no MATLAB sessions launched'
        capacity = capacity_check()
        write(root / 'capacity-preflight.json', capacity)
        assert capacity['affinity_cpus'] >= 4 and capacity['available_kib'] > 16*1024**2 and capacity['cpu_busy_pct'] < 50
        for number in range(4):
            session = Session(root, number, stop)
            sessions.append(session)
            status('starting_licensed_sessions', ready_sessions=number)
            session.wait_ready()
            health = service_health()
            assert health['ok'], 'ServiceHost unhealthy after startup'
        status('running', matlab_pids=[session.process.pid for session in sessions])
        queue = iter(jobs)
        last_network = time.monotonic()
        with ThreadPoolExecutor(max_workers=4) as executor, (root / 'results-Nucleoveq.jsonl').open('a') as output:
            for session in sessions:
                job = next(queue, None)
                if job is not None:
                    pending[executor.submit(execute, session, job)] = (session, job)
            while pending:
                completed, _ = wait(pending, timeout=5, return_when=FIRST_COMPLETED)
                health = service_health()
                if time.monotonic()-last_network > 300:
                    network = network_check()
                    last_network = time.monotonic()
                if not health['ok'] or not network['ok'] or (root / 'STOP').exists():
                    halted = True
                    stop.set()
                available = []
                for future in completed:
                    session, job = pending.pop(future)
                    row = future.result()
                    assert row['key'] == module.jid(job) and row['key'] not in seen
                    output.write(json.dumps(row) + '\n')
                    output.flush()
                    os.fsync(output.fileno())
                    seen[row['key']] = row
                    if row['status'] != 'completed':
                        halted = True
                        stop.set()
                    available.append(session)
                if not halted:
                    for session in available:
                        job = next(queue, None)
                        if job is not None:
                            pending[executor.submit(execute, session, job)] = (session, job)
                status('halted_health_or_job_error' if halted else 'running', in_flight=len(pending),
                       matlab_pids=[session.process.pid for session in sessions])
        assert not halted, 'Recovery stopped at first job/network/ServiceHost failure; all attempts retained'
        status('complete' if len(seen) == 20880 else 'pilot_complete')
    except BaseException as failure:
        stop.set()
        status('needs_review', reason=str(failure))
        raise
    finally:
        stop.set()
        for session in sessions:
            session.close()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('action', choices=['prepare', 'run'])
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--original', type=Path)
    parser.add_argument('--limit', type=int, default=0)
    arguments = parser.parse_args()
    if arguments.action == 'prepare':
        prepare(arguments.original, arguments.root)
    else:
        run(arguments.root, arguments.limit)


if __name__ == '__main__':
    main()
