"""Focused checks for weighted online edits and coordinate changes."""
from types import SimpleNamespace
import unittest

from cirr_online_warmstart import online_update


class OnlineTests(unittest.TestCase):
    def call(self,reference,reads,calls=None,insertions=None,score=4):
        return online_update(reference,reads,
            lambda r,t:SimpleNamespace(score=score),
            lambda a:(calls or {},insertions or {},len(reference)))

    def test_positive_evidence_can_change_a_base(self):
        self.assertEqual(self.call('AAAA',['CCCC'],{1:'C'}).theta,'ACAA')

    def test_small_weights_accumulate_and_tie_retains_current(self):
        self.assertEqual(self.call('AAAA',['CCCC']*2,{1:'C'},score=1).theta,'AAAA')
        self.assertEqual(self.call('AAAA',['CCCC']*3,{1:'C'},score=1).theta,'ACAA')

    def test_insertion_and_deletion_update_state_length(self):
        self.assertEqual(self.call('AAAA',['CCCCC'],{1:'A'},{2:'G'},score=5).theta,'AAGAA')
        self.assertEqual(self.call('AAAA',['CCCC'],{1:'-'}).theta,'AAA')

    def test_new_alignment_sees_updated_coordinates(self):
        seen=[]
        def align(r,theta):seen.append(theta);return SimpleNamespace(score=4)
        out=online_update('AAAA',['CCCC','CCCC'],align,lambda a:({1:'C'},{},4))
        self.assertEqual(seen,['AAAA','ACAA']);self.assertEqual(out.theta,'ACAA')

    def test_fixed_order_replay_matches(self):
        a=self.call('AAAA',['CCCC']*4,{1:'C'})
        b=self.call('AAAA',['CCCC']*4,{1:'C'})
        self.assertEqual(a,b)

    def test_no_alignment_retains_reference(self):
        out=online_update('ACGT',['AAAA'],lambda r,t:None,lambda a:({}, {},0))
        self.assertEqual(out.theta,'ACGT')


if __name__=='__main__':unittest.main()
