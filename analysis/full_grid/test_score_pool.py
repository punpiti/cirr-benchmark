from concurrent.futures import Future
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import score_pool
import scored_nucleoveq
import prepare_process_scoring


class ScorePoolTests(unittest.TestCase):
    def test_evaluation_preserves_inputs_options_and_result(self):
        expected = dict(f1=0.9, c_theta=100, w_theta=10, u_t=12)
        future = Future()
        future.set_result(expected)
        pool = object.__new__(score_pool.ScorePool)
        with patch.object(score_pool, 'EVALUATE', return_value=expected) as original:
            result = score_pool.score('ACGT', 'GTAC', dict(normalize_strand=True, normalize_circular_origin=True))
            original.assert_called_once_with('ACGT', 'GTAC', normalize_strand=True, normalize_circular_origin=True)
            self.assertEqual(result, expected)
        with patch.object(score_pool, 'ProcessPoolExecutor') as executor:
            pool.executor = executor
            executor.submit.return_value = future
            self.assertEqual(pool.evaluate('ACGT', 'GTAC', normalize_strand=True), expected)
            executor.submit.assert_called_once_with(score_pool.score, 'ACGT', 'GTAC', {'normalize_strand': True})

    def test_controller_installs_then_restores_exact_evaluator(self):
        import hashlib
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            checkpoint = b'checkpoint\n'
            (root / 'results-Nucleoveq.jsonl').write_bytes(checkpoint)
            (root / 'scoring-plan.json').write_text(json.dumps(dict(operations_sha256={}, scoring_workers=8,
                 initial_matlab_workers=32, checkpoint_bytes=len(checkpoint), checkpoint_prefix_sha256=hashlib.sha256(checkpoint).hexdigest())))
            original = lambda *args, **kwargs: {'f1': 1}
            common = SimpleNamespace(evaluate_theta_vs_target=original)

            def initialize(controller, root):
                controller.module = SimpleNamespace(M={'common': common})
                controller.ceiling = 32
                controller.event = lambda *args, **kwargs: None

            with patch.object(scored_nucleoveq.adaptive.Controller, '__init__', initialize), \
                 patch.object(scored_nucleoveq, 'ScorePool') as factory:
                pool = factory.return_value
                controller = scored_nucleoveq.ScoredController(root)
                factory.assert_called_once_with(root, 8)
                self.assertIs(common.evaluate_theta_vs_target, pool.evaluate)
                self.assertEqual(controller.target, 32)
                controller.close()
                self.assertIs(common.evaluate_theta_vs_target, original)
                pool.close.assert_called_once()

    def test_generated_watcher_pins_new_scorer_and_keeps_checkpoint(self):
        import hashlib
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            (root / 'ops').mkdir()
            (root / 'jobs-Nucleoveq-MATLAB').mkdir()
            checkpoint = (json.dumps(dict(key='existing', status='completed')) + '\n').encode()
            (root / 'results-Nucleoveq.jsonl').write_bytes(checkpoint)
            (root / 'scoring-transition-start.json').write_text(json.dumps(dict(old_runner=9999999999,
                  checkpoint_bytes=len(checkpoint), checkpoint_prefix_sha256=hashlib.sha256(checkpoint).hexdigest(), authorization='test')))
            source = Path(prepare_process_scoring.__file__).parent
            for name in ['watch_adaptive.py', 'scored_nucleoveq.py', 'score_pool.py', 'adaptive_nucleoveq.py', 'recover_nucleoveq.py', 'recovery_worker.m']:
                (root / 'ops' / name).write_bytes((source / name).read_bytes())
            (root / 'score-pool-qa.json').write_text('{}\n')
            (root / 'plan.json').write_text('{}\n')
            prepare_process_scoring.finish(root)
            self.assertEqual((root / 'results-Nucleoveq.jsonl').read_bytes(), checkpoint)
            generated = (root / 'ops/watch_scored.py').read_text()
            self.assertIn('ops/scored_nucleoveq.py', generated)
            self.assertIn('ops/score_pool.py', generated)
            self.assertIn('scoring-plan.json', generated)
            self.assertIn('scoring-watch-plan.json', generated)
            self.assertIn('parallel_scoring_workers=8', generated)


if __name__ == '__main__':
    unittest.main()
