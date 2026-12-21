"""Worker batch pass against a real temporary queue; no scientific jobs run."""
import json
from pathlib import Path
from types import SimpleNamespace
import unittest

import pool_queue as q
import pool_worker as w
from test_pool_queue import PoolTests


class FakeExecutor:
    def __init__(self):
        self.submitted = []

    def submit(self, fn, job):
        self.submitted.append(job)
        return object()


class LocalClient:
    def __init__(self, db, base, now):
        self.db, self.base, self.now = db, base, now

    def call(self, request):
        return q.dispatch_batch(self.db, {**self.base, **request}, now=self.now)


class BatchPassTests(PoolTests):
    def make(self, now=0, parallel=2, prefetch=1):
        self.work = Path(self.tmp.name) / 'worker'
        (self.work / 'spool').mkdir(parents=True, exist_ok=True)
        args = SimpleNamespace(parallel=parallel, prefetch=prefetch, work_dir=self.work)
        return args, LocalClient(self.db, self.base, now), FakeExecutor()

    def test_fills_slots_plus_prefetch_in_one_pass(self):
        args, client, executor = self.make()
        active = {}
        finished = w.batch_pass(args, client, executor, self.work / 'spool', active, False, True)
        self.assertFalse(finished)
        self.assertEqual(len(active), 3)
        self.assertEqual(len(executor.submitted), 3)
        status = json.loads((self.work / 'worker_status.json').read_text())
        self.assertEqual(status['pool']['leased'], 3)

    def test_submits_spool_and_renews_leases(self):
        args, client, executor = self.make()
        active = {}
        w.batch_pass(args, client, executor, self.work / 'spool', active, False, True)
        future, claim = next(iter(active.items()))
        del active[future]
        w.atomic_json(self.work / 'spool' / f"{claim['token']}.json", {'op': 'submit', **self.result(claim)})
        client.now = 200
        w.batch_pass(args, client, executor, self.work / 'spool', active, False, True)
        self.assertTrue((self.work / 'spool' / f"{claim['token']}.accepted").exists())
        # The two remaining leases were renewed at t=200, so at t=241 only fresh jobs are claimable.
        reclaimed = {json.dumps(c['job']) for c in active.values()}
        again = self.call('claim', now=241)
        self.assertNotIn(json.dumps(again['job']), reclaimed)

    def test_stopping_claims_nothing(self):
        args, client, executor = self.make()
        active = {}
        w.batch_pass(args, client, executor, self.work / 'spool', active, True, True)
        self.assertEqual(active, {})

    def test_slot_error_raised_after_claims_kept(self):
        args, client, executor = self.make()
        active = {}
        w.atomic_json(self.work / 'spool' / 'bad.json', {'op': 'submit', 'job': ['x'], 'token': 't', 'row': {}})
        client.now = 0
        bad_base = dict(self.base)
        client.base = bad_base
        with self.assertRaises(RuntimeError):
            # A malformed spooled submit errors in its slot; the claims still apply.
            self.db.execute("UPDATE jobs SET state='leased', token='t', expires=1e18 WHERE rowid=1")
            self.db.execute("UPDATE jobs SET id='[\"x\"]' WHERE rowid=1")
            w.batch_pass(args, client, executor, self.work / 'spool', active, False, False)
        self.assertEqual(len(active), 3)
        self.assertTrue((self.work / 'spool' / 'bad.json').exists())


if __name__ == '__main__':
    unittest.main()
