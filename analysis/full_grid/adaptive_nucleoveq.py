"""Checkpointed adaptive concurrency and bounded infrastructure-only recovery."""
from collections import Counter, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
import fcntl
import hashlib
import json
import os
from pathlib import Path
import signal
import sys
import threading
import time

import recover_nucleoveq as base


def append(path, value):
    with path.open('a') as output:
        output.write(json.dumps(value) + '\n')
        output.flush()
        os.fsync(output.fileno())


def retryable(row, session_log):
    message = str(row.get('error', ''))
    return row['status'] == 'error' and (
        any(term in session_log for term in base.INFRASTRUCTURE)
        or 'Persistent MATLAB process exited' in message
        or 'Controller reset after infrastructure failure' in message)


def reduced_workers(workers):
    return max(1, workers // 2)


def reset_service(root):
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            if entry.stat().st_uid != os.getuid():
                continue
            if (entry / 'comm').read_text().strip() == 'MATLAB':
                raise RuntimeError('Cannot reset shared ServiceHost while another MATLAB session is active')
        except FileNotFoundError:
            continue
    stopped = []
    for entry in Path('/proc').iterdir():
        if not entry.name.isdigit():
            continue
        try:
            if entry.stat().st_uid != os.getuid():
                continue
            command = (entry / 'cmdline').read_bytes()
            if b'/MathWorksServiceHost\x00service\x00' not in command:
                continue
            if str(Path.home() / '.MathWorks').encode() not in command:
                continue
            process = int(entry.name)
            os.kill(process, signal.SIGTERM)
            for attempt in range(20):
                if not entry.exists():
                    break
                time.sleep(0.5)
            if entry.exists():
                os.kill(process, signal.SIGKILL)
            stopped.append(process)
        except (FileNotFoundError, ProcessLookupError):
            continue
    append(root / 'adaptive-events.jsonl', dict(event='service_reset_after_draining', pids=stopped, unix=time.time()))


class Controller:
    def __init__(self, root):
        self.root = root
        self.plan = json.loads((root / 'adaptive-plan.json').read_text())
        for name, digest in self.plan['operations_sha256'].items():
            assert base.sha(root / name) == digest, name
        self.module, scientific = base.load_runner(root)
        self.expected = {self.module.jid(job): job for job in scientific['jobs'] if job['method'] == 'Nucleoveq'}
        data = (root / 'results-Nucleoveq.jsonl').read_bytes()
        assert data.endswith(b'\n')
        assert hashlib.sha256(data[:self.plan['checkpoint_bytes']]).hexdigest() == self.plan['checkpoint_prefix_sha256']
        recovery_plan = json.loads((root / 'recovery-plan.json').read_text())
        assert base.sha(Path(recovery_plan['original_root']) / 'results-Nucleoveq.jsonl') == recovery_plan['original_results_sha256']
        rows = [json.loads(line) for line in data.splitlines()]
        self.seen = {row['key']: row for row in rows}
        assert len(rows) == len(self.seen) and set(self.seen) <= set(self.expected)
        assert all(row['status'] == 'completed' for row in rows)
        self.initial = len(self.seen)
        self.jobs = deque(job for key, job in self.expected.items() if key not in self.seen)
        self.stop = threading.Event()
        self.local = threading.local()
        self.sessions = []
        self.pending = {}
        self.counter = 0
        self.ceiling = min(self.plan['max_workers'], len(os.sched_getaffinity(0)))
        self.target = min(self.plan['initial_workers'], self.ceiling)
        self.maximum = 0
        self.health = {}
        self.network = {}
        self.started = time.time()
        self.retries = Counter()
        self.failures = 0
        self.reset_cycles = 0
        self.startup_failures = 0
        self.reset_needed = False
        self.reset_started = None
        self.reset_reason = None
        self.last_growth = time.monotonic()
        self.growth_checkpoint = len(self.seen)
        self.last_network = 0
        self.module.M['p'].command = self.command
        if (root / 'adaptive-attempts.jsonl').exists():
            for line in (root / 'adaptive-attempts.jsonl').read_text().splitlines():
                attempt = json.loads(line)
                if attempt['status'] != 'completed':
                    self.retries[attempt['key']] += 1
        self.validate_checkpoint_files()

    def event(self, event, **extra):
        append(self.root / 'adaptive-events.jsonl', dict(event=event, unix=time.time(), **extra))

    def status(self, stage, **extra):
        value = dict(stage=stage, pid=os.getpid(), updated_unix=time.time(), started_unix=self.started,
                     finished=len(self.seen), planned=len(self.expected), statuses={'completed': len(self.seen)},
                     new_results=len(self.seen)-self.initial, workers=len(self.sessions), target_workers=self.target,
                     learned_ceiling=self.ceiling, max_workers_observed=self.maximum,
                     in_flight=len(self.pending), queued=len(self.jobs), infrastructure_failures=self.failures,
                     reset_cycles=self.reset_cycles,
                     matlab_pids=[session.process.pid for session in self.sessions], health=self.health,
                     network=self.network, reset_reason=self.reset_reason, **extra)
        base.write(self.root / 'adaptive-status.json', value)
        base.write(self.root / 'recovery-status.json', value)

    def validate_checkpoint_files(self):
        for work in (self.root / 'jobs-Nucleoveq-MATLAB').iterdir():
            if work.name in self.seen:
                continue
            result = work / 'result.json'
            if not result.exists():
                assert not (work / 'nucleoveq.fasta').exists(), 'Uncommitted sequence needs explicit salvage, never rerun it silently'
                continue
            row = json.loads(result.read_text())
            assert row['key'] == work.name and work.name in self.expected
            assert row['status'] == 'completed', 'Pre-existing failed attempt needs an audited recovery record'
            self.record_success(row, 'salvaged_durable_result_without_reexecution')
        self.jobs = deque(job for job in self.jobs if self.module.jid(job) not in self.seen)

    def command(self, *args):
        return self.local.session.execute(*args)

    def execute(self, session, job):
        self.local.session = session
        return self.module.one(job)

    def record_success(self, row, origin):
        assert row['key'] not in self.seen and row['status'] == 'completed'
        assert all(row[name] == value for name, value in self.expected[row['key']].items())
        append(self.root / 'results-Nucleoveq.jsonl', row)
        self.seen[row['key']] = row
        append(self.root / 'adaptive-attempts.jsonl', dict(key=row['key'], status='completed', origin=origin,
               row_sha256=base.sha(self.root / 'jobs-Nucleoveq-MATLAB' / row['key'] / 'result.json'), unix=time.time()))

    def request_reset(self, reason):
        if self.reset_needed:
            return
        self.reset_needed = True
        self.reset_started = time.monotonic()
        self.reset_reason = reason
        self.ceiling = reduced_workers(len(self.sessions) or self.target)
        self.target = self.ceiling
        self.event('backoff_and_drain', reason=reason, new_ceiling=self.ceiling)

    def collect(self, completed):
        fatal = None
        for future in completed:
            session, job = self.pending.pop(future)
            row = future.result()
            if row['status'] == 'completed':
                self.record_success(row, 'adaptive_run')
                continue
            work = self.root / 'jobs-Nucleoveq-MATLAB' / row['key']
            log = (work / 'method.log').read_text(errors='replace') if (work / 'method.log').exists() else ''
            startup = (session.mailbox / 'startup.log').read_text(errors='replace')
            recoverable = retryable(row, log + startup)
            forced = self.reset_needed and 'Persistent MATLAB process exited' in str(row.get('error', ''))
            self.retries[row['key']] += 1
            self.failures += 1
            archive = self.root / 'failed-attempts' / row['key'] / f'attempt-{self.retries[row["key"]]}'
            archive.parent.mkdir(parents=True, exist_ok=True)
            assert not work.is_symlink() and not archive.exists()
            work.rename(archive)
            append(self.root / 'adaptive-attempts.jsonl', dict(key=row['key'], status=row['status'],
                   error=row.get('error'), retryable=recoverable, forced_reset=forced,
                   attempt=self.retries[row['key']], archive=str(archive.relative_to(self.root)),
                   row_sha256=base.sha(archive / 'result.json'), unix=time.time()))
            if not recoverable or self.retries[row['key']] >= self.plan['max_attempts_per_key']:
                fatal = f'Job {row["key"]} needs review; retained terminal attempt {archive}'
            else:
                self.jobs.appendleft(job)
                self.request_reset('infrastructure_job_failure')
        if fatal:
            self.stop.set()
            raise RuntimeError(fatal)

    def refresh_network(self):
        self.status('checking_network' if not self.sessions else 'running')
        self.network = base.network_check()
        self.last_network = time.monotonic()
        self.event('network_check', result=self.network)
        return self.network['ok']

    def await_network(self):
        deadline = time.monotonic() + 900
        while not self.refresh_network():
            self.status('waiting_for_KU_internet_or_authentication')
            if time.monotonic() > deadline:
                raise RuntimeError('Network/captive-portal check failed for 15 minutes; existing credentials require user attention')
            time.sleep(30)

    def add_session(self):
        self.counter += 1
        self.status('starting_licensed_session')
        session = base.Session(self.root, self.counter, self.stop)
        self.sessions.append(session)
        try:
            session.wait_ready()
        except Exception as failure:
            session.close()
            self.sessions.remove(session)
            self.event('startup_failure', mailbox=str(session.mailbox), reason=str(failure))
            self.startup_failures += 1
            if self.startup_failures >= 3:
                self.stop.set()
                raise RuntimeError('Three licensed startup failures; normal account/network access needs attention') from failure
            self.request_reset('licensed_session_startup_failed')
            return False
        self.startup_failures = 0
        self.maximum = max(self.maximum, len(self.sessions))
        self.health = base.service_health()
        if not self.health['ok']:
            self.request_reset('ServiceHost_or_memory_unhealthy')
            return False
        self.event('session_added', workers=len(self.sessions), matlab_pid=session.process.pid)
        return True

    def retire_sessions(self):
        for session in self.sessions:
            session.close()
        self.sessions.clear()

    def run(self):
        capacity = base.capacity_check()
        base.write(self.root / 'adaptive-capacity-preflight.json', capacity)
        assert capacity['available_kib'] > 16*1024**2 and capacity['cpu_busy_pct'] < 80
        self.await_network()
        self.status('starting')
        try:
            with ThreadPoolExecutor(max_workers=self.ceiling) as executor:
                while self.jobs or self.pending:
                    completed, _ = wait(self.pending, timeout=2, return_when=FIRST_COMPLETED) if self.pending else (set(), set())
                    self.collect(completed)
                    self.health = base.service_health() if self.sessions else {}
                    if (self.root / 'STOP').exists():
                        self.stop.set()
                        raise RuntimeError('STOP requested; completed outputs and attempts retained')
                    if self.sessions and not self.health['ok']:
                        self.request_reset('ServiceHost_or_memory_unhealthy')
                    if time.monotonic()-self.last_network > 300 and not self.refresh_network():
                        self.request_reset('KU_network_or_authentication_unavailable')
                    if self.reset_needed:
                        self.status('draining_for_reset')
                        if self.pending:
                            if time.monotonic()-self.reset_started > 120:
                                for session in self.sessions:
                                    if session.process.poll() is None:
                                        os.killpg(session.process.pid, signal.SIGTERM)
                            continue
                        self.retire_sessions()
                        self.reset_cycles += 1
                        if self.reset_cycles > 8:
                            raise RuntimeError('Eight reset cycles exhausted; all attempts retained for review')
                        self.await_network()
                        reset_service(self.root)
                        self.stop.clear()
                        self.reset_needed = False
                        self.reset_started = None
                        self.last_growth = time.monotonic()
                        self.growth_checkpoint = len(self.seen)
                        self.event('reset_complete', target=self.target)
                    if not self.pending and not self.jobs:
                        break
                    capacity = None
                    if not self.sessions or (time.monotonic()-self.last_growth >= self.plan['growth_interval_seconds']
                                             and len(self.seen)-self.growth_checkpoint >= len(self.sessions)
                                             and self.target < self.ceiling):
                        capacity = base.capacity_check()
                        if capacity['available_kib'] > 16*1024**2:
                            self.target = min(self.ceiling, self.target+self.plan['growth_step']) if self.sessions else self.target
                            self.last_growth = time.monotonic()
                            self.growth_checkpoint = len(self.seen)
                            self.event('target_workers', target=self.target, capacity=capacity)
                    while len(self.sessions) < min(self.target, len(self.jobs)+len(self.pending)) and not self.reset_needed:
                        self.status('starting_licensed_session')
                        if not self.add_session():
                            break
                    if self.reset_needed:
                        continue
                    busy = {session for session, job in self.pending.values()}
                    for session in self.sessions:
                        if session in busy or not self.jobs:
                            continue
                        job = self.jobs.popleft()
                        self.pending[executor.submit(self.execute, session, job)] = (session, job)
                    self.status('running')
            assert len(self.seen) == len(self.expected)
            self.status('complete')
        except BaseException as failure:
            self.stop.set()
            self.status('needs_review', reason=str(failure))
            raise
        finally:
            self.stop.set()
            self.retire_sessions()


def main():
    root = Path(sys.argv[1])
    with (root / 'recovery.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        Controller(root).run()


if __name__ == '__main__':
    main()
