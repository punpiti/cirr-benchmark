"""Run the unchanged frozen evaluator in isolated Python processes."""
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import os

import recover_nucleoveq as base


EVALUATE = None


def initialize(root):
    global EVALUATE
    from pathlib import Path
    module, plan = base.load_runner(Path(root))
    EVALUATE = module.M['common'].evaluate_theta_vs_target


def score(theta, target, options):
    return EVALUATE(theta, target, **options)


def ready():
    return os.getpid()


class ScorePool:
    def __init__(self, root, workers):
        self.executor = ProcessPoolExecutor(max_workers=workers, mp_context=multiprocessing.get_context('spawn'),
                                            initializer=initialize, initargs=(str(root),))
        self.ready_pids = [future.result(timeout=120) for future in
                           [self.executor.submit(ready) for number in range(workers)]]

    def evaluate(self, theta, target, **options):
        return self.executor.submit(score, theta, target, options).result(timeout=3600)

    def close(self):
        self.executor.shutdown(wait=True, cancel_futures=True)
