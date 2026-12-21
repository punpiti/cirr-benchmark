"""Adaptive MATLAB sessions with process-based frozen evaluation."""
import fcntl
import hashlib
import json
from pathlib import Path
import sys

import adaptive_nucleoveq as adaptive
import recover_nucleoveq as base
from score_pool import ScorePool


class ScoredController(adaptive.Controller):
    def __init__(self, root):
        scoring = json.loads((root / 'scoring-plan.json').read_text())
        for name, digest in scoring['operations_sha256'].items():
            assert base.sha(root / name) == digest, name
        data = (root / 'results-Nucleoveq.jsonl').read_bytes()
        assert hashlib.sha256(data[:scoring['checkpoint_bytes']]).hexdigest() == scoring['checkpoint_prefix_sha256']
        self.scoring_workers = scoring['scoring_workers']
        super().__init__(root)
        self.target = min(scoring['initial_matlab_workers'], self.ceiling)
        self.evaluator = self.module.M['common'].evaluate_theta_vs_target
        self.pool = ScorePool(root, self.scoring_workers)
        self.module.M['common'].evaluate_theta_vs_target = self.pool.evaluate
        self.event('process_scoring_enabled', workers=self.scoring_workers, ready_pids=self.pool.ready_pids)

    def status(self, stage, **extra):
        super().status(stage, scoring_workers=self.scoring_workers, execution_epoch='process-scoring', **extra)

    def close(self):
        self.module.M['common'].evaluate_theta_vs_target = self.evaluator
        self.pool.close()


if __name__ == '__main__':
    root = Path(sys.argv[1])
    with (root / 'recovery.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        controller = ScoredController(root)
        try:
            controller.run()
        finally:
            controller.close()
