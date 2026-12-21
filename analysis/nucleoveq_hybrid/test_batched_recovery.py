import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import run_batched_recovery as recovery


class BatchedRecoveryTests(unittest.TestCase):
    def test_attempt_counts_only_noncompleted(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            rows = [dict(key='a', status='infrastructure_error'),
                    dict(key='a', status='completed'),
                    dict(key='b', status='batch_interrupted')]
            (root / 'attempts.jsonl').write_text(
                ''.join(json.dumps(row) + '\n' for row in rows))
            self.assertEqual(recovery.attempt_counts(root), {'a': 1, 'b': 1})

    def test_infrastructure_terms_cover_observed_failure(self):
        message = 'Unable to communicate with required MathWorks services (error 5001).'
        self.assertTrue(any(term in message for term in recovery.INFRASTRUCTURE))

    def test_atomic_write_replaces_without_torn_json(self):
        with TemporaryDirectory() as temporary:
            path = Path(temporary) / 'status.json'
            recovery.write(path, {'value': 1})
            recovery.write(path, {'value': 2})
            self.assertEqual(json.loads(path.read_text()), {'value': 2})
            self.assertFalse(path.with_suffix('.json.tmp').exists())


if __name__ == '__main__':
    unittest.main()
