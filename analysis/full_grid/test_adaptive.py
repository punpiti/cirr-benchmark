from concurrent.futures import Future
import json
import hashlib
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import adaptive_nucleoveq as adaptive


class AdaptiveTests(unittest.TestCase):
    def test_backoff_reaches_one_without_zero_workers(self):
        self.assertEqual([adaptive.reduced_workers(count) for count in [32, 16, 8, 4, 2, 1]], [16, 8, 4, 2, 1, 1])

    def test_scientific_exception_is_not_automatically_retried(self):
        self.assertFalse(adaptive.retryable({'status': 'error', 'error': 'MATLAB exit 1'}, 'Undefined function alignreadsvq'))
        self.assertFalse(adaptive.retryable({'status': 'timeout', 'error': '3600 seconds'}, ''))
        self.assertTrue(adaptive.retryable({'status': 'error', 'error': 'MATLAB exit 1'}, 'Unable to communicate with required MathWorks services (error 5001).'))
        self.assertTrue(adaptive.retryable({'status': 'error', 'error': 'Persistent MATLAB process exited'}, ''))

    def test_failed_attempt_is_archived_before_retry_and_completed_key_is_not_appended(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            work = root / 'jobs-Nucleoveq-MATLAB' / 'job-key'
            work.mkdir(parents=True)
            row = dict(key='job-key', status='error', error='MATLAB exit 1')
            (work / 'result.json').write_text(json.dumps(row))
            (work / 'method.log').write_text('Unable to communicate with required MathWorks services (error 5001).')
            mailbox = root / 'mailbox'
            mailbox.mkdir()
            (mailbox / 'startup.log').write_text('')
            controller = object.__new__(adaptive.Controller)
            controller.root = root
            controller.retries = adaptive.Counter()
            controller.failures = 0
            controller.reset_needed = False
            controller.jobs = adaptive.deque()
            controller.plan = {'max_attempts_per_key': 3}
            controller.sessions = [object() for number in range(16)]
            controller.target = 16
            controller.event = lambda *args, **kwargs: None
            future = Future()
            future.set_result(row)
            job = dict(key='job-key')
            controller.pending = {future: (SimpleNamespace(mailbox=mailbox), job)}
            controller.collect({future})
            self.assertFalse(work.exists())
            self.assertTrue((root / 'failed-attempts/job-key/attempt-1/result.json').exists())
            self.assertEqual(list(controller.jobs), [job])
            self.assertEqual(controller.ceiling, 8)
            self.assertTrue(controller.reset_needed)
            self.assertFalse((root / 'results-Nucleoveq.jsonl').exists())
            receipt = json.loads((root / 'adaptive-attempts.jsonl').read_text())
            self.assertEqual(receipt['attempt'], 1)

    def test_duplicate_success_is_rejected_before_modifying_results(self):
        controller = object.__new__(adaptive.Controller)
        controller.seen = {'existing': {'status': 'completed'}}
        with self.assertRaises(AssertionError):
            controller.record_success(dict(key='existing', status='completed'), 'test')

    def test_shared_service_reset_refuses_active_matlab(self):
        with TemporaryDirectory() as temporary:
            entry = Path(temporary) / 'process'
            entry.mkdir()
            (entry / 'comm').write_text('MATLAB')
            class Process:
                name = '1234'
                def stat(self):
                    return SimpleNamespace(st_uid=adaptive.os.getuid())
                def __truediv__(self, name):
                    return entry / name
            with patch.object(adaptive.Path, 'iterdir', return_value=iter([Process()])), \
                 patch.object(adaptive.os, 'kill') as terminate:
                with self.assertRaisesRegex(RuntimeError, 'another MATLAB'):
                    adaptive.reset_service(Path(temporary))
                terminate.assert_not_called()

    def run_controller_case(self, fail_once):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / 'jobs-Nucleoveq-MATLAB').mkdir()
            existing = dict(key='existing', method='Nucleoveq', status='completed')
            (root / 'results-Nucleoveq.jsonl').write_text(json.dumps(existing) + '\n')
            plan = dict(operations_sha256={}, max_workers=32, initial_workers=8,
                        growth_step=8, growth_interval_seconds=60, max_attempts_per_key=3)
            checkpoint = (root / 'results-Nucleoveq.jsonl').read_bytes()
            plan.update(checkpoint_bytes=len(checkpoint), checkpoint_prefix_sha256=hashlib.sha256(checkpoint).hexdigest())
            (root / 'recovery-plan.json').write_text(json.dumps(dict(original_root=str(root), original_results_sha256=hashlib.sha256(checkpoint).hexdigest())))
            (root / 'adaptive-plan.json').write_text(json.dumps(plan))
            jobs = [dict(key=key, method='Nucleoveq') for key in ['existing', 'new-one', 'new-two']]
            attempted = []

            def one(job):
                attempted.append(job['key'])
                work = root / 'jobs-Nucleoveq-MATLAB' / job['key']
                work.mkdir()
                failed = fail_once and job['key'] == 'new-one' and attempted.count(job['key']) == 1
                row = dict(job, status='error' if failed else 'completed')
                if failed:
                    row['error'] = 'MATLAB exit 1'
                (work / 'method.log').write_text('Unable to communicate with required MathWorks services (error 5001).' if failed else '')
                (work / 'result.json').write_text(json.dumps(row))
                return row

            class Session:
                def __init__(self, root, number, stop):
                    self.process = SimpleNamespace(pid=number)
                    self.mailbox = root / f'session-{number}'
                    self.mailbox.mkdir()
                    (self.mailbox / 'startup.log').write_text('')
                def wait_ready(self):
                    return None
                def close(self):
                    return None

            module = SimpleNamespace(jid=lambda job: job['key'], one=one, M={'p': SimpleNamespace()})
            with patch.object(adaptive.base, 'load_runner', return_value=(module, {'jobs': jobs})), \
                 patch.object(adaptive.base, 'capacity_check', return_value=dict(available_kib=120*1024**2, cpu_busy_pct=0)), \
                 patch.object(adaptive.base, 'network_check', return_value={'ok': True}), \
                 patch.object(adaptive.base, 'service_health', return_value={'ok': True}), \
                 patch.object(adaptive.base, 'Session', Session), \
                 patch.object(adaptive, 'reset_service') as reset:
                adaptive.Controller(root).run()
            self.assertCountEqual(attempted, ['new-one', 'new-two', 'new-one'] if fail_once else ['new-one', 'new-two'])
            self.assertEqual(reset.call_count, 1 if fail_once else 0)
            rows = [json.loads(line) for line in (root / 'results-Nucleoveq.jsonl').read_text().splitlines()]
            self.assertEqual(len(rows), 3)
            self.assertEqual(json.loads((root / 'adaptive-status.json').read_text())['stage'], 'complete')

    def test_controller_finishes_pending_keys_without_reexecuting_checkpoint(self):
        self.run_controller_case(False)

    def test_service_failure_resets_and_resumes_same_key_once_with_preserved_attempt(self):
        self.run_controller_case(True)


if __name__ == '__main__':
    unittest.main()
