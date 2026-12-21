"""Instrument kindel's actual low-depth branch; retain current coordinate base."""
import inspect,json,sys
from pathlib import Path
from kindel import kindel as K

def install(reference, mode):
    source=inspect.getsource(K.consensus_sequence)
    old='            consensus_seq += "N"\n            changes[pos] = "N"'
    new='''            FALLBACK_EVENTS.append(dict(position=pos, depth=aligned_depth, reference_base=FALLBACK_REFERENCE[pos]))
            consensus_seq += FALLBACK_REFERENCE[pos] if FALLBACK_MODE == "retain" else "N"
            changes[pos] = "N"'''
    assert source.count(old)==1
    namespace=dict(K.__dict__,FALLBACK_EVENTS=[],FALLBACK_REFERENCE=reference,FALLBACK_MODE=mode)
    exec(source.replace(old,new),namespace)
    patched=namespace['consensus_sequence']
    def wrapped(weights,*args,**kwargs):
        assert len(weights)==len(reference),(len(weights),len(reference))
        return patched(weights,*args,**kwargs)
    K.consensus_sequence=wrapped
    return namespace['FALLBACK_EVENTS']

def diagnostic():
    from collections import defaultdict
    original=K.consensus_sequence
    reference='ACGTG'
    weights=[dict(A=4,C=0,G=0,T=0,N=0),dict(A=0,C=0,G=0,T=0,N=0),dict(A=0,C=0,G=4,T=0,N=0),dict(A=0,C=0,G=0,T=0,N=0),dict(A=0,C=0,G=4,T=0,N=0)]
    ins=[defaultdict(int) for _ in range(6)];ins[0]['TT']=3
    dels=[0,3,0,0,0,0]
    args=(weights,ins,dels,None,False,3,False)
    expected=original(*args)
    install(reference,'masked');assert K.consensus_sequence(*args)==expected
    K.consensus_sequence=original
    events=install(reference,'retain');result=K.consensus_sequence(*args)
    assert result[0]=='ttAGTG',result
    assert events==[dict(position=3,depth=0,reference_base='T')]
    print(json.dumps(dict(status='passed',masked=expected[0],retained=result[0],coordinate_after_insertion_and_deletion=3)))

if __name__=='__main__':
    if sys.argv[1]=='diagnostic':diagnostic()
    else:
        bam,ref,mode,trace=sys.argv[1:]
        reference=''.join(Path(ref).read_text().splitlines()[1:]).upper()
        events=install(reference,mode)
        result=K.bam_to_consensus(bam,min_depth=3,min_overlap=7)
        Path(trace).write_text(json.dumps(events)+'\n')
        for record in result.consensuses:print('>'+record.name+'\n'+record.sequence)
