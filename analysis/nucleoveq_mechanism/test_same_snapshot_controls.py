import functools
import json
from pathlib import Path
from types import SimpleNamespace
import tempfile
import unittest
from unittest.mock import patch

import run_same_snapshot_controls as run


class SameSnapshotControlsTests(unittest.TestCase):
    def exercise(self, arm):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            job=dict(arm=arm,reference='ref',target='target',depth=1,replicate=0,
                     divergence='same-order',orientation='forward')
            calls=[]
            work=root/'jobs'/run.job_id(job)
            def sequence(name):
                if name=='target':self.assertTrue((work/'theta.fasta.gz').exists())
                return 'ACGT'
            def method(reference,reads,**kwargs):
                calls.append(kwargs);return SimpleNamespace(theta='ACGT',history=[])
            def score(theta,target,**kwargs):
                self.assertTrue((work/'theta.fasta.gz').exists())
                self.assertEqual(kwargs,dict(normalize_strand=False,normalize_circular_origin=False))
                return dict(f1=1.,identity_pct=100.,precision=1.,recall=1.,c_theta=4,w_theta=0,u_t=0)
            state=dict(followup=SimpleNamespace(seq=sequence),run_asem=method,run_hybrid=method,
                common=SimpleNamespace(evaluate_theta_vs_target=score),
                strict_align=functools.partial(lambda **kwargs:None,tau=.5))
            with patch.dict(run.base.M,state,clear=True),patch.object(run.base,'load_reads',return_value=['ACGT']):
                row=run.execute(root,'planhash',job)
                self.assertEqual(row['status'],'completed')
                self.assertEqual(run.execute(root,'planhash',job),row)
                self.assertEqual(len(calls),1)
                with self.assertRaises(AssertionError):run.execute(root,'different-plan',job)
            self.assertEqual(calls[0]['max_iterations'],6)
            self.assertEqual(calls[0]['n_workers'],1)
            return calls[0]

    def test_cirr_strict_configuration_and_truth_boundary(self):
        self.assertEqual(self.exercise('CIRR_tau050')['tau'],.5)

    def test_hybrid_strict_configuration_and_truth_boundary(self):
        settings=self.exercise('Hybrid_read_tau050')
        self.assertEqual(settings['align_read_fn'].keywords['tau'],.5)
        self.assertEqual(settings['contig_tau'],.25)
        self.assertEqual(settings['min_anchor_len'],300)
        self.assertEqual(settings['boundary_flank'],150)

    def test_torn_tail_quarantines_only_incomplete_final_record(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'results.jsonl'
            row=dict(key='kept',status='completed')
            first=(json.dumps(row)+'\n').encode();tail=b'{"key":"unfinished'
            path.write_bytes(first+tail)
            self.assertEqual(run.recover_aggregate(path),{'kept':row})
            self.assertEqual(path.read_bytes(),first)
            self.assertEqual(list(path.parent.glob('torn-tail-*.bin'))[0].read_bytes(),tail)

    def test_valid_final_record_without_newline_is_retained(self):
        with tempfile.TemporaryDirectory() as folder:
            path=Path(folder)/'results.jsonl';row=dict(key='kept')
            path.write_text(json.dumps(row))
            self.assertEqual(run.recover_aggregate(path),{'kept':row})
            self.assertTrue(path.read_bytes().endswith(b'\n'))


if __name__=='__main__':unittest.main()
