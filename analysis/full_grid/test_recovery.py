import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import recover_nucleoveq as recovery


class RecoveryTests(unittest.TestCase):
    def test_only_logged_infrastructure_errors_are_retryable(self):
        self.assertTrue(recovery.is_infrastructure({'status': 'error'}, 'Unable to communicate with required MathWorks services (error 5001).'))
        self.assertFalse(recovery.is_infrastructure({'status': 'error'}, 'Invalid MEX-file'))
        self.assertFalse(recovery.is_infrastructure({'status': 'completed'}, 'Unable to communicate with required MathWorks services'))

    def test_captive_redirect_and_failed_tls_are_rejected(self):
        for stdout, returncode in [('200 0 https://login.ku.ac.th/', 0),
                                   ('200 0 http://login.mathworks.com/', 0),
                                   ('200 60 https://login.mathworks.com/', 60),
                                   ('200 0 https://mathworks.com.attacker.invalid/', 0)]:
            with self.subTest(stdout=stdout), patch.object(recovery.subprocess, 'run', return_value=SimpleNamespace(stdout=stdout, returncode=returncode)):
                self.assertFalse(recovery.network_check()['ok'])

    def test_tls_endpoint_404_is_transport_only(self):
        with patch.object(recovery.subprocess, 'run', return_value=SimpleNamespace(stdout='404 0 https://services.mathworks.com/', returncode=0)):
            self.assertTrue(recovery.network_check()['ok'])

    def run_scenario(self, failure, network_ok=True):
        with TemporaryDirectory() as temporary:
            original = Path(temporary) / 'original'
            original.mkdir()
            (original / 'results-Nucleoveq.jsonl').write_text('unchanged original\n')
            root = Path(temporary) / 'recovery'
            root.mkdir()
            (root / 'results-Nucleoveq.jsonl').write_text('')
            recovery.write(root / 'recovery-plan.json', dict(original_root=str(original),
                           original_results_sha256=recovery.sha(original / 'results-Nucleoveq.jsonl'), operations_sha256={}))
            jobs = [dict(method='Nucleoveq', key=str(number)) for number in range(20)]
            attempted = []
            closed = []

            def one(job):
                attempted.append(job['key'])
                return dict(key=job['key'], status='error' if failure else 'completed')

            class FakeSession:
                def __init__(self, root, number, stop):
                    self.process = SimpleNamespace(pid=number)
                def wait_ready(self):
                    return None
                def close(self):
                    closed.append(self.process.pid)

            module = SimpleNamespace(jid=lambda job: job['key'], one=one, M={'p': SimpleNamespace()})
            with patch.object(recovery, 'load_runner', return_value=(module, {'jobs': jobs})), \
                 patch.object(recovery, 'network_check', return_value={'ok': network_ok}), \
                 patch.object(recovery, 'capacity_check', return_value=dict(affinity_cpus=4, available_kib=32*1024**2, cpu_busy_pct=0)), \
                 patch.object(recovery, 'service_health', return_value={'ok': True}), \
                 patch.object(recovery, 'Session', FakeSession):
                if failure or not network_ok:
                    with self.assertRaises((AssertionError, RuntimeError)):
                        recovery.run(root, 0)
                else:
                    recovery.run(root, 0)
            status = json.loads((root / 'recovery-status.json').read_text())
            rows = [json.loads(line) for line in (root / 'results-Nucleoveq.jsonl').read_text().splitlines()]
            self.assertEqual((original / 'results-Nucleoveq.jsonl').read_text(), 'unchanged original\n')
            return attempted, closed, status, rows

    def test_first_error_stops_dispatch_and_preserves_all_inflight_attempts(self):
        attempted, closed, status, rows = self.run_scenario(True)
        self.assertLessEqual(len(attempted), 4)
        self.assertEqual(len(rows), len(attempted))
        self.assertEqual(status['stage'], 'needs_review')
        self.assertEqual(len(closed), 4)

    def test_no_matlab_started_when_network_gate_fails(self):
        attempted, closed, status, rows = self.run_scenario(False, network_ok=False)
        self.assertEqual((attempted, closed, rows), ([], [], []))
        self.assertEqual(status['stage'], 'needs_review')

    def test_successful_jobs_are_written_once(self):
        attempted, closed, status, rows = self.run_scenario(False)
        self.assertEqual(len(attempted), 20)
        self.assertEqual(len({row['key'] for row in rows}), 20)
        self.assertEqual(status['stage'], 'pilot_complete')
        self.assertEqual(len(closed), 4)


if __name__ == '__main__':
    unittest.main()
