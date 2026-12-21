"""Independent experimental online evidence update for CIRR.

This module uses no Nucleoveq source, runtime, output sequence or API. It
implements weighted categorical evidence on the current reference using an
injected local aligner. Its first read pass can replace the first batch pass
in a six-pass refinement schedule. The evidence weights are heuristic,
not calibrated posterior probabilities.
"""
from __future__ import annotations

from dataclasses import dataclass
import hashlib
import statistics
from typing import Callable

BASES='ACGT'
INDEX={b:i for i,b in enumerate(BASES+'-')}


@dataclass
class OnlineResult:
    theta: str
    history: dict


def _prior(base: str,mass: float) -> list[float]:
    values=[0.0]*5
    if base in INDEX:values[INDEX[base]]=mass
    else:values[:4]=[mass/4]*4
    return values


def _call(weights: list[float],current: str,position: int,context: str) -> str:
    total=sum(weights)
    if weights[4]>total/2:return '-'
    largest=max(weights[:4])
    if current=='-' and weights[4]>=largest:return '-'
    winners=[BASES[i] for i,v in enumerate(weights[:4]) if abs(v-largest)<=1e-12]
    if current in winners:return current
    if len(winners)==1:return winners[0]
    digest=hashlib.blake2b(f'{position}:{context}'.encode(),digest_size=8).digest()
    return winners[int.from_bytes(digest,'big')%len(winners)]


def online_update(reference: str,reads: list[str],align: Callable,observations: Callable,
                  prior_mass: float=.25) -> OnlineResult:
    """Update after each read using score/(2*full_read_length) evidence weight.

    Each current column starts with prior_mass on its reference base. Every
    positive local placement adds a bounded weight to its observed bases or
    gaps. Accepted edits update the coordinates used by the next read. State
    survives while a column remains present; deleted columns are removed.
    Insertions start with prior_mass on a gap and retain a gap in a tie.
    """
    if prior_mass<=0:raise ValueError('prior_mass must be positive')
    theta=reference.upper()
    if not theta:raise ValueError('a nonempty initial reference is required')
    states=[_prior(b,prior_mass) for b in theta]
    positive=changed=inserted=deleted=0
    weights=[]
    for read in reads:
        if not read:continue
        aln=align(read,theta)
        if aln is None or aln.score<=0:continue
        q=min(1.0,max(0.0,float(aln.score)/(2*len(read))))
        if q<=0:continue
        positive+=1;weights.append(q)
        calls,insertions,_=observations(aln)
        calls={int(p):b for p,b in calls.items() if 0<=p<len(theta) and b in INDEX}
        insertions={int(p):s for p,s in insertions.items() if 0<=p<=len(theta) and s}
        if not calls and not insertions:continue
        for pos,base in calls.items():states[pos][INDEX[base]]+=q
        start=min([*calls,*insertions])
        end=max([p+1 for p in calls]+list(insertions))
        emitted=[];replacement=[]
        for pos in range(start,end+1):
            for base in insertions.get(pos,''):
                if base not in BASES:continue
                evidence=_prior('-',prior_mass);evidence[INDEX[base]]+=q
                called=_call(evidence,'-',pos,theta[max(0,pos-10):pos+10])
                if called!='-':
                    emitted.append(called);replacement.append(evidence);inserted+=1
            if pos<end:
                called=_call(states[pos],theta[pos],pos,theta[max(0,pos-10):pos+10])
                if called=='-':deleted+=1
                else:emitted.append(called);replacement.append(states[pos])
        next_theta=theta[:start]+''.join(emitted)+theta[end:]
        if not next_theta:raise ValueError('online update deleted the entire reference')
        changed+=next_theta!=theta
        theta=next_theta
        states=states[:start]+replacement+states[end:]
        assert len(states)==len(theta)
    return OnlineResult(theta,dict(input_reads=len(reads),positive_placements=positive,
        reads_changing_reference=changed,inserted_bases=inserted,deleted_bases=deleted,
        initial_length=len(reference),final_length=len(theta),prior_mass=prior_mass,
        mean_evidence_weight=statistics.mean(weights) if weights else 0.0,
        median_evidence_weight=statistics.median(weights) if weights else 0.0))
