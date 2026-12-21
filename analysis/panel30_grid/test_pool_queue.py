"""Queue failure/recovery tests; no scientific jobs or external tools run."""
import base64
import csv
import gzip
import hashlib
import json
from pathlib import Path
import sqlite3
import tempfile
import unittest
from unittest.mock import patch

import pool_queue as q


class PoolTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        (self.root / 'snapshot').mkdir()
        (self.root / 'snapshot.json').write_text(json.dumps({'input_sha256': {}, 'source_sha256': {}}))
        (self.root / 'panel30').mkdir()
        (self.root / 'panel30/execution_contract.json').write_text('{}')
        with (self.root / 'panel30/results.csv').open('w', newline='') as handle:
            csv.writer(handle).writerow([*q.KEYS, 'status', 'host', 'f1', 'identity_pct', 'recall', 'precision', 'theta_len', 'theta_fasta', 'theta_sha256'])
        with patch.object(q, 'ordered_pairs', return_value=[('Ref', 'Target')]):
            self.assertEqual(q.initialize(self.root)['total'], 168)
        self.db = q.connect(self.root)
        self.base = {'snapshot': q.signature(self.root), 'contract': {}, 'owner': 'think'}

    def tearDown(self):
        self.db.close()
        self.tmp.cleanup()

    def call(self, op, now=0, **kwargs):
        return q.dispatch(self.db, {**self.base, 'op': op, **kwargs}, now=now)

    def result(self, claim):
        row = dict(zip(q.KEYS, claim['job']))
        sequence = 'ACGT'
        row.update(status='completed', host='think', f1=1, identity_pct=100, recall=1, precision=1,
                   theta_len=4, theta_fasta=f"thetas/{row['method']}/Ref__Target__1X__r0.fa.gz",
                   theta_sha256=hashlib.sha256(sequence.encode()).hexdigest())
        return {'job': claim['job'], 'token': claim['token'], 'row': row,
                'assembly': base64.b64encode(gzip.compress(b'>test\nACGT\n')).decode()}

    def batch(self, requests, now=0, **base):
        return q.dispatch_batch(self.db, {**self.base, **base, 'op': 'batch', 'requests': requests}, now=now)['results']

    def test_batch_claims_distinct_jobs_and_submits(self):
        claims = self.batch([{'op': 'claim'}] * 3)
        self.assertEqual(len({json.dumps(c['job']) for c in claims}), 3)
        results = self.batch([{'op': 'submit', **self.result(claims[0])},
                              {'op': 'heartbeat', 'job': claims[1]['job'], 'token': claims[1]['token']},
                              {'op': 'status'}], now=200)
        self.assertTrue(results[0]['accepted'])
        self.assertTrue(results[1]['accepted'])
        self.assertEqual(results[2]['done'], 1)
        # The heartbeat extended claims[1]; claims[2] expired and is reclaimed first.
        again = self.call('claim', now=241)
        self.assertEqual(again['job'], claims[2]['job'])

    def test_batch_error_is_isolated_per_slot(self):
        claim = self.call('claim')
        results = self.batch([{'op': 'claim', 'contract': {'other': 1}},
                              {'op': 'heartbeat', 'job': claim['job'], 'token': claim['token']},
                              {'op': 'nonsense'}])
        self.assertIn('contract differs', results[0]['error'])
        self.assertTrue(results[1]['accepted'])
        self.assertIn('unknown operation', results[2]['error'])

    def test_two_workers_claim_distinct_jobs(self):
        first = self.call('claim')
        second = self.call('claim', owner='worker-m')
        self.assertNotEqual(first['job'], second['job'])

    def test_expiry_reclaims_and_rejects_late_result(self):
        first = self.call('claim')
        second = self.call('claim', now=241, owner='worker-m')
        self.assertEqual(first['job'], second['job'])
        self.assertFalse(self.call('submit', now=242, **self.result(first))['accepted'])

    def test_heartbeat_extends_lease(self):
        first = self.call('claim')
        self.call('heartbeat', now=200, job=first['job'], token=first['token'])
        second = self.call('claim', now=241)
        self.assertNotEqual(first['job'], second['job'])

    def test_submission_survives_lost_ack_and_exports(self):
        claim = self.call('claim')
        result = self.result(claim)
        self.assertTrue(self.call('submit', **result)['accepted'])
        self.assertTrue(self.call('submit', **result)['already_done'])
        output = self.root / 'export'
        self.assertEqual(q.export(self.root, output)['exported'], 1)
        with (output / 'results.csv').open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 1)
        self.assertEqual(gzip.decompress((output / rows[0]['theta_fasta']).read_bytes()), b'>test\nACGT\n')

    def test_corrupt_artifact_rolls_back(self):
        claim = self.call('claim')
        result = self.result(claim)
        result['row']['theta_sha256'] = 'wrong'
        with self.assertRaisesRegex(ValueError, 'SHA256'):
            self.call('submit', **result)
        self.assertEqual(self.call('status')['leased'], 1)
        self.assertNotIn('done', self.call('status'))

    def test_mismatched_contract_cannot_claim(self):
        with self.assertRaisesRegex(ValueError, 'contract'):
            self.call('claim', contract={'different': True})
        self.assertEqual(self.call('status')['pending'], 168)

    def test_parallel_connections_do_not_double_claim(self):
        from concurrent.futures import ThreadPoolExecutor
        def claim_one(_):
            db = q.connect(self.root)
            try:
                return q.dispatch(db, {**self.base, 'op': 'claim'})['job']
            finally:
                db.close()
        with ThreadPoolExecutor(max_workers=8) as pool:
            jobs = list(pool.map(claim_one, range(16)))
        self.assertEqual(len(set(map(tuple, jobs))), 16)

    def test_reinitialize_preserves_existing_pool(self):
        self.call('claim')
        with self.assertRaisesRegex(ValueError, 'already initialized'):
            q.initialize(self.root)
        self.assertEqual(self.call('status')['leased'], 1)

    def test_path_traversal_rejected(self):
        claim = self.call('claim')
        result = self.result(claim)
        result['row']['theta_fasta'] = '../../outside.fa.gz'
        with self.assertRaisesRegex(ValueError, 'path'):
            self.call('submit', **result)

    def test_original_runner_lock_blocks_import(self):
        import fcntl
        with (self.root / '.pipeline.lock').open('a+') as handle:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
            with self.assertRaises(BlockingIOError):
                q.initialize(self.root)

    def test_standalone_launcher_refuses_pool(self):
        import subprocess
        command = ['bash', str(Path(q.__file__).with_name('launch_run.sh')), str(self.root)]
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('pool handoff', result.stderr)

    def test_status_report_reads_pool(self):
        import subprocess
        import sys
        self.call('claim')
        result = subprocess.run([sys.executable, str(Path(q.__file__).with_name('status_run.py')),
                                 '--root', str(self.root), '--json'], capture_output=True, text=True, check=True)
        report = json.loads(result.stdout)
        self.assertEqual(report['pool']['leased'], 1)
        self.assertEqual(report['pool']['pending'], 167)


if __name__ == '__main__':
    unittest.main()
