"""Measure the first-iteration placement bottleneck at read tau 0.50 vs 0.25."""
from __future__ import annotations

import argparse
import functools
import gzip
import hashlib
import importlib.util
import json
import os
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

M: dict = {}


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def init(source_root: str | Path, data_root: str | Path) -> None:
    source_root, data_root = Path(source_root), Path(data_root)
    sys.path.insert(0, str(source_root / "deps"))
    spec = importlib.util.spec_from_file_location("admission_snapshot", source_root / "frozen-followup/run_followup.py")
    followup = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(followup)
    followup.load(source_root / "frozen-followup")
    from asem_core import CombinedAlignmentCounts, accumulate_alignment
    from common import align_local
    M.update(source_root=source_root, data_root=data_root, followup=followup,
             align_local=align_local, counts=CombinedAlignmentCounts, accumulate=accumulate_alignment)


@functools.lru_cache(maxsize=64)
def reads(target: str, replicate: int) -> list[str]:
    name = f"{target}_1_{replicate}.json.gz"
    manifest = json.loads((M["data_root"] / "inputs-manifest.json").read_text())
    path = M["data_root"] / "inputs" / name
    assert sha(path) == manifest[name]["cache_sha256"]
    with gzip.open(path, "rt") as handle:
        value = json.load(handle)
    assert hashlib.sha256("\n".join(value).encode()).hexdigest() == manifest[name]["reads_sha256"]
    return value


def longest_zero_run(depths: np.ndarray) -> int:
    zero = depths == 0
    if not zero.any():
        return 0
    padded = np.concatenate(([False], zero, [False])).astype(np.int8)
    edges = np.diff(padded)
    starts, ends = np.flatnonzero(edges == 1), np.flatnonzero(edges == -1)
    return int((ends - starts).max())


def one(job: dict) -> dict:
    reference = M["followup"].seq(job["reference"])
    input_reads = reads(job["target"], int(job["replicate"]))
    layouts = {0.50: M["counts"].empty(len(reference)), 0.25: M["counts"].empty(len(reference))}
    accepted = {0.50: 0, 0.25: 0}
    scores = []
    for read in input_reads:
        alignment = M["align_local"](read, reference)
        normalized = alignment.score / (2.0 * len(read)) if alignment is not None else float("-inf")
        scores.append(normalized)
        for tau in (0.50, 0.25):
            if alignment is not None and normalized >= tau:
                accepted[tau] += 1
                M["accumulate"](layouts[tau], alignment, len(reference))
    row = {**job, "n_reads": len(input_reads), "reads_sha256": hashlib.sha256("\n".join(input_reads).encode()).hexdigest()}
    finite = np.asarray([score for score in scores if np.isfinite(score)])
    row.update(score_q10=float(np.quantile(finite, 0.10)), score_q50=float(np.quantile(finite, 0.50)), score_q90=float(np.quantile(finite, 0.90)))
    for tau, suffix in ((0.50, "050"), (0.25, "025")):
        depths = layouts[tau].reference_depths()
        row[f"accepted_tau{suffix}"] = accepted[tau]
        row[f"accepted_fraction_tau{suffix}"] = accepted[tau] / len(input_reads)
        row[f"zero_depth_fraction_tau{suffix}"] = float((depths == 0).mean())
        row[f"longest_zero_run_tau{suffix}"] = longest_zero_run(depths)
    row["newly_admitted_reads"] = accepted[0.25] - accepted[0.50]
    row["newly_admitted_fraction"] = row["newly_admitted_reads"] / len(input_reads)
    return row


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--source-root", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=32)
    args = parser.parse_args()
    init(args.source_root, args.data_root)
    jobs = [row for row in json.loads((args.data_root / "base-jobs.json").read_text()) if int(row["depth"]) == 1]
    jobs = [{"reference": row["reference"], "target": row["target"], "divergence": row["divergence"], "depth": 1, "replicate": int(row["replicate"])} for row in jobs]
    assert len(jobs) == 2610
    with ProcessPoolExecutor(max_workers=args.workers, initializer=init, initargs=(args.source_root, args.data_root)) as pool:
        rows = list(pool.map(one, jobs, chunksize=4))
    data = pd.DataFrame(rows).sort_values(["divergence", "reference", "target", "replicate"])
    assert len(data) == 2610
    assert (data.accepted_tau025 >= data.accepted_tau050).all()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    data.to_csv(args.out, index=False)
    summary = []
    metrics = ["accepted_fraction_tau050", "accepted_fraction_tau025", "newly_admitted_fraction", "zero_depth_fraction_tau050", "zero_depth_fraction_tau025", "longest_zero_run_tau050", "longest_zero_run_tau025"]
    for scope, group in [("overall", data), *[(tier, data[data.divergence.eq(tier)]) for tier in sorted(data.divergence.unique())]]:
        record = {"scope": scope, "jobs": len(group), "ordered_pairs": group[["reference", "target"]].drop_duplicates().shape[0]}
        record.update({metric: float(group[metric].mean()) for metric in metrics})
        summary.append(record)
    summary_path = args.out.with_name(args.out.stem + "_summary.csv")
    pd.DataFrame(summary).to_csv(summary_path, index=False)
    receipt = {
        "status": "passed",
        "jobs": len(data),
        "question": "How much does tau 0.50 reject at the initial reference, and what coverage holes does tau 0.25 close?",
        "scope": "First alignment iteration only; exact accepted 1X forward reads and divergent starting references.",
        "threshold_interpretation": "For an ungapped full-length alignment with match +2 and mismatch -3, tau 0.50 corresponds to identity >=0.80 and tau 0.25 to identity >=0.70.",
        "source_sha256": {"runner": sha(Path(__file__)), "base-jobs.json": sha(args.data_root / "base-jobs.json"), "inputs-manifest.json": sha(args.data_root / "inputs-manifest.json")},
        "outputs_sha256": {args.out.name: sha(args.out), summary_path.name: sha(summary_path)},
    }
    receipt_path = args.out.with_name(args.out.stem + "_qa.json")
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
