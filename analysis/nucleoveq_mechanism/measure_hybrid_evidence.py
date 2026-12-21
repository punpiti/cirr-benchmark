"""Observe Hybrid contig lengths, evidence counts and workload without source edits.

The diagnostic replays the twelve pre-existing control pairs at 1X/4X/8X,
replicate zero and read thresholds .50/.25. Existing full-panel histories are
extracted separately. Instrumentation does not replace production outcomes.
"""
from __future__ import annotations

import argparse
import collections
from concurrent.futures import ProcessPoolExecutor, as_completed
import functools
import gzip
import hashlib
import json
import os
from pathlib import Path
import time

for _name in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[_name] = '1'

import run_4x8x_threshold_factorial as base


def stable_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True).encode()).hexdigest()


def summarize_history(job, history, cohort):
    rows = []
    for h in history:
        n = job['n_reads']
        assert h['n_placed'] + h['n_unplaced'] == n
        assert h['n_boundary_reads'] <= h['n_placed']
        assert len(h['contig_lengths_anchored']) == h['n_contigs_anchored']
        rows.append(dict(
            cohort=cohort, reference=job['reference'], target=job['target'],
            divergence=job['divergence'], depth=job['depth'], replicate=job['replicate'],
            arm=job['arm'], iteration=h['iteration'], n_reads=n,
            n_placed=h['n_placed'], n_unplaced=h['n_unplaced'],
            n_boundary_reads=h['n_boundary_reads'], n_contigs=h['n_contigs'],
            n_contigs_anchored=h['n_contigs_anchored'],
            consensus_rows=h['n_placed'] + h['n_contigs_anchored'],
            consensus_rows_over_reads=(h['n_placed'] + h['n_contigs_anchored']) / n,
            placed_plus_all_contigs=h['n_placed'] + h['n_contigs'],
            aligned_objects=n + h['n_contigs'],
            anchored_lengths=h['contig_lengths_anchored'],
            theta_changed=h['theta_changed'],
        ))
    return rows


def extract_history(root, output, cohort):
    raw = (root/'results.jsonl').read_bytes()
    # Freeze only newline-terminated rows while an independent campaign runs.
    raw = raw[:raw.rfind(b'\n')+1]
    jobs = [json.loads(line) for line in raw.splitlines()]
    rows = []
    sources = {}
    for job in jobs:
        if job['arm'] != 'Hybrid_read_tau025' or job['status'] != 'completed':
            continue
        path = root/'jobs'/job['key']/'iteration_history.json'
        payload = path.read_bytes()
        sources[job['key']] = hashlib.sha256(payload).hexdigest()
        rows.extend(summarize_history(job, json.loads(payload), cohort))
    output.mkdir(parents=True, exist_ok=True)
    with gzip.open(output/f'{cohort}.jsonl.gz', 'wt') as handle:
        for row in rows:
            handle.write(json.dumps(row, sort_keys=True)+'\n')
    base.write_json(output/f'{cohort}-receipt.json', dict(
        cohort=cohort, root=str(root), extraction_unix=time.time(),
        results_snapshot_sha256=hashlib.sha256(raw).hexdigest(),
        results_snapshot_rows=len(jobs), hybrid_jobs=len(sources), iteration_rows=len(rows),
        history_sha256=sources,
        missing_fields=['lengths of contigs rejected by anchoring', 'candidate counts',
                        'reference length per iteration', 'stage timings'],
    ))
    print(json.dumps(dict(cohort=cohort, hybrid_jobs=len(sources), iterations=len(rows))))


def make_plan(root, source, data):
    assert not (root/'plan.json').exists()
    base.init(source, data)
    pairs = base.M['followup'].select_pairs()
    assert len(pairs) == 12
    jobs = [dict(reference=ref, target=target, divergence=tier, depth=depth,
                 replicate=0, read_tau=tau)
            for tier, ref, target in pairs for depth in (1, 4, 8) for tau in (0.5, 0.25)]
    assert len(jobs) == 72
    pins = [source/'frozen-followup/followup_snapshot.json',
            source/'frozen-followup/run_followup.py', data/'inputs-manifest.json',
            Path(__file__), Path(base.__file__)]
    base.write_json(root/'plan.json', dict(
        created_unix=time.time(), jobs=jobs, source=str(source), data=str(data),
        source_sha256={str(p):base.sha(p) for p in pins},
        selection='All twelve pre-existing seed-20261101 control pairs; replicate zero; depths 1,4,8; both read thresholds.',
        purpose='Contig length distributions, effective consensus rows, candidate workload and conditional average cost model.',
        inference='Selected-pair descriptive diagnostic; instrumented wall times are not controlled performance comparisons.',
    ))


def init_worker(source, data):
    base.init(source, data)
    os.nice(5)


def instrument_job(root, job, expected):
    import asem_hybrid as hybrid
    from cirr_placement import _align_read_cirr
    reads = base.load_reads(job['target'], job['depth'], job['replicate'])
    ref = base.M['followup'].seq(job['reference'])
    originals = {name:getattr(hybrid, name) for name in
                 ('assemble_overlap_contigs', 'anchor_contigs', 'suffix_prefix_overlap', 'build_theta')}
    observed = []
    current = {}
    verify = collections.Counter()

    def overlap(a, b, minimum):
        verify['calls'] += 1
        value = originals['suffix_prefix_overlap'](a, b, minimum)
        verify['positive'] += value > 0
        return value

    def assemble(pool_reads, *args, **kwargs):
        nonlocal current
        current = dict(assembly_called=True, assembly_pool_reads=len(pool_reads),
                       assembly_pool_bases=sum(map(len,pool_reads)))
        verify.clear()
        start=time.perf_counter()
        contigs = originals['assemble_overlap_contigs'](pool_reads, *args, **kwargs)
        current.update(assembly_seconds=time.perf_counter()-start,
            all_contig_lengths=list(map(len,contigs)), candidate_verifications=verify['calls'],
            positive_overlap_edges=verify['positive'])
        assert len(contigs) <= len(pool_reads)
        # Count seed-index hits independently; both orientations and self hits
        # are included because the candidate loop visits them before filtering.
        oriented=list(pool_reads)+[hybrid.reverse_complement(r) for r in pool_reads]
        prefix=collections.Counter(r[:20] for r in oriented if len(r)>=20)
        current['seed_hits']=sum(prefix[r[i:i+20]] for r in oriented for i in range(max(0,len(r)-19)))
        return contigs

    def anchor(contigs, theta, *args, **kwargs):
        start=time.perf_counter()
        accepted=originals['anchor_contigs'](contigs, theta, *args, **kwargs)
        current.update(anchor_seconds=time.perf_counter()-start,
            anchor_reference_len=len(theta), anchored_lengths_observed=[len(c) for c,a in accepted])
        return accepted

    def consensus(theta, counts, *args, **kwargs):
        start=time.perf_counter()
        value=originals['build_theta'](theta, counts, *args, **kwargs)
        current.update(reference_len=len(theta), consensus_seconds=time.perf_counter()-start)
        observed.append(dict(current))
        current.clear()
        return value

    hybrid.suffix_prefix_overlap=overlap
    hybrid.assemble_overlap_contigs=assemble
    hybrid.anchor_contigs=anchor
    hybrid.build_theta=consensus
    started=time.perf_counter()
    try:
        result=hybrid.run_asem_hybrid_loop(ref, reads,
            align_read_fn=functools.partial(_align_read_cirr, tau=job['read_tau']),
            contig_tau=.25, min_anchor_len=300, boundary_flank=150,
            max_iterations=6, n_workers=1)
    finally:
        for name,value in originals.items():setattr(hybrid,name,value)
    duration=time.perf_counter()-started
    digest=hashlib.sha256(result.theta.upper().encode()).hexdigest()
    baseline=expected.get((job['reference'],job['target'],job['depth'],job['replicate'],job['read_tau']))
    if baseline: assert digest == baseline, (job,digest,baseline)
    assert len(observed)==len(result.history)
    tagged=dict(job, arm='H0' if job['read_tau']==.5 else 'Hread25',n_reads=len(reads))
    rows=summarize_history(tagged,[vars(h) for h in result.history],'instrumented_selected')
    for row, extra in zip(rows,observed):
        row.update(extra)
        assert row.get('anchored_lengths_observed',[])==row['anchored_lengths']
        assert len(row.get('all_contig_lengths',[])) == row['n_contigs']
        if row.get('assembly_called'):
            assert row['assembly_pool_reads']==row['n_unplaced']+row['n_boundary_reads']
        row['total_contig_bases']=sum(row.get('all_contig_lengths',[]))
        row['dp_base_work_ratio']=1+row['total_contig_bases']/sum(map(len,reads))
    record=dict(job=job,theta_sha256=digest,baseline_hash_checked=baseline is not None,
        reads_sha256=hashlib.sha256('\n'.join(reads).encode()).hexdigest(),
        elapsed_s=duration,iterations=rows)
    base.write_json(root/'jobs'/f'{stable_sha(job)[:24]}.json',record)
    return record


def run_diagnostic(root, workers, accepted_grid, one_x_root, extension_root):
    plan=json.loads((root/'plan.json').read_text())
    for path,digest in plan['source_sha256'].items():assert base.sha(Path(path))==digest,path
    expected={}
    with gzip.open(accepted_grid,'rt') as handle:
        for line in handle:
            row=json.loads(line)
            if row['method']=='CIRR-Hybrid' and row['status']=='completed':
                expected[row['reference'],row['target'],row['depth'],row['replicate'],.5]=row['theta_sha256']
    for run_root in (one_x_root,extension_root):
        raw=(run_root/'results.jsonl').read_bytes();raw=raw[:raw.rfind(b'\n')+1]
        for line in raw.splitlines():
            row=json.loads(line)
            if row['arm']=='Hybrid_read_tau025' and row['status']=='completed':
                expected[row['reference'],row['target'],row['depth'],row['replicate'],.25]=row['theta_sha256']
    (root/'jobs').mkdir(exist_ok=True)
    records=[]
    pending=[]
    for job in plan['jobs']:
        path=root/'jobs'/f'{stable_sha(job)[:24]}.json'
        if path.exists():records.append(json.loads(path.read_text()))
        else:pending.append(job)
    with ProcessPoolExecutor(max_workers=workers,initializer=init_worker,
            initargs=(plan['source'],plan['data'])) as pool:
        futures=[pool.submit(instrument_job,root,job,expected) for job in pending]
        for future in as_completed(futures):
            records.append(future.result())
            base.write_json(root/'status.json',dict(stage='running',finished=len(records),planned=len(plan['jobs'])))
    base.write_json(root/'measurements.json',records)
    base.write_json(root/'status.json',dict(stage='complete',finished=len(records),planned=len(plan['jobs']),
        baseline_hashes_checked=sum(r['baseline_hash_checked'] for r in records),
        iterations=sum(len(r['iterations']) for r in records)))


def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('action',choices=['extract','plan','run'])
    parser.add_argument('--root',type=Path,required=True)
    parser.add_argument('--output',type=Path)
    parser.add_argument('--cohort')
    parser.add_argument('--source',type=Path)
    parser.add_argument('--data',type=Path)
    parser.add_argument('--workers',type=int,default=8)
    parser.add_argument('--accepted-grid',type=Path)
    parser.add_argument('--one-x-root',type=Path)
    parser.add_argument('--extension-root',type=Path)
    args=parser.parse_args()
    args.root.mkdir(parents=True,exist_ok=True)
    if args.action=='extract':extract_history(args.root,args.output,args.cohort)
    elif args.action=='plan':make_plan(args.root,args.source,args.data)
    else:run_diagnostic(args.root,args.workers,args.accepted_grid,args.one_x_root,args.extension_root)


if __name__=='__main__':main()
