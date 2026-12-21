"""Run the exact-input 4X/8X extension of the read-threshold factorial.

The accepted C0/H0 outcomes remain read-only. This runner adds C1 and
Hread25 on all 870 ordered pairs, two depths, and three replicates. Each
short wave recreates its worker pool, while every completed job is fsynced.

Target truth is unavailable to the methods and is used only after each output
has been fixed.  Plans are immutable, terminal rows are append-only, and every
input/output hash is checked before acceptance.
"""
from __future__ import annotations

import argparse
import collections
import fcntl
import functools
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

M: dict = {}
ARMS = ("CIRR_tau025", "Hybrid_read_tau025")


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path: Path, value: object) -> None:
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w") as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    temporary.replace(path)


def job_id(job: dict) -> str:
    return hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest()[:24]


def init(source_root: str | Path, data_root: str | Path) -> None:
    source_root, data_root = Path(source_root), Path(data_root)
    sys.path.insert(0, str(source_root / "deps"))
    spec = importlib.util.spec_from_file_location(
        "threshold_factorial_snapshot", source_root / "frozen-followup/run_followup.py"
    )
    followup = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(followup)
    followup.load(source_root / "frozen-followup")
    from asem_hybrid import run_asem_hybrid_loop
    from cirr_placement import _align_read_cirr, run_asem

    M.update(
        source_root=source_root,
        data_root=data_root,
        followup=followup,
        common=followup.M["common"],
        run_asem=run_asem,
        run_hybrid=run_asem_hybrid_loop,
        permissive_align=functools.partial(_align_read_cirr, tau=0.25),
    )


def verify_plan(root: Path) -> dict:
    plan = json.loads((root / "plan.json").read_text())
    assert sha(Path(__file__)) == plan["runner_sha256"]
    for path, expected in plan["source_sha256"].items():
        assert sha(Path(path)) == expected, path
    return plan


def make_plan(root: Path, source_root: Path, data_root: Path) -> None:
    assert not (root / "plan.json").exists(), "existing immutable plan retained"
    init(source_root, data_root)
    base = json.loads((data_root / "base-jobs.json").read_text())
    base = [row for row in base if int(row["depth"]) in (4, 8)]
    assert len(base) == 870 * 3 * 2
    assert len({(row["reference"], row["target"], row["depth"], row["replicate"]) for row in base}) == len(base)
    jobs = []
    for row in base:
        for arm in ARMS:
            jobs.append({
                "arm": arm,
                "reference": row["reference"],
                "target": row["target"],
                "divergence": row["divergence"],
                "depth": int(row["depth"]),
                "replicate": int(row["replicate"]),
                "orientation": "forward",
            })
    assert len(jobs) == 2 * 870 * 3 * 2
    assert len({job_id(job) for job in jobs}) == len(jobs)
    pins = [
        source_root / "frozen-followup/followup_snapshot.json",
        source_root / "frozen-followup/run_followup.py",
        data_root / "plan.json",
        data_root / "inputs-manifest.json",
        data_root / "base-jobs.json",
    ]
    write_json(root / "plan.json", {
        "created_unix": time.time(),
        "question": "At 4X and 8X, does the complete Hybrid module retain benefit after relaxing direct-read admission?",
        "design": "2x2 exact-input factorial: read tau 0.50/0.25 x assembly off/on; this run adds the tau=0.25 cells.",
        "jobs": jobs,
        "runner_sha256": sha(Path(__file__)),
        "source_sha256": {str(path): sha(path) for path in pins},
        "settings": {
            "CIRR_tau025": {"read_tau": 0.25, "assembly": False, "max_iterations": 6},
            "Hybrid_read_tau025": {
                "read_tau": 0.25,
                "assembly": True,
                "contig_tau": 0.25,
                "min_anchor_len": 300,
                "boundary_flank": 150,
                "max_iterations": 6,
            },
        },
        "primary_outcomes": ["identity_pct"],
        "secondary_outcomes": ["f1", "c_theta", "w_theta", "u_t", "precision", "recall"],
        "analysis": "Exact-key C0/H0 reuse from accepted S12; average three replicates within each ordered pair, report each depth and tier separately; identity/F1 W/T/L, species-deletion sensitivity, and admission-by-module interaction; no independent-pair p-values.",
        "constraints": [
            "Exact accepted 4X and 8X forward-read lists; no resimulation.",
            "Target truth withheld until output exists.",
            "No score-selected retry or output replacement.",
            "All 870 ordered pairs and three replicates retained.",
            "Species and ordered pairs are reused; estimates are descriptive, not independent population tests.",
        ],
    })


@functools.lru_cache(maxsize=64)
def load_reads(target: str, depth: int, replicate: int) -> list[str]:
    data_root = M["data_root"]
    name = f"{target}_{depth}_{replicate}.json.gz"
    manifest = json.loads((data_root / "inputs-manifest.json").read_text())
    path = data_root / "inputs" / name
    assert sha(path) == manifest[name]["cache_sha256"]
    with gzip.open(path, "rt") as handle:
        reads = json.load(handle)
    digest = hashlib.sha256("\n".join(reads).encode()).hexdigest()
    assert digest == manifest[name]["reads_sha256"]
    return reads


def execute(root: Path, plan_sha256: str, job: dict) -> dict:
    slug = job_id(job)
    work = root / "jobs" / slug
    work.mkdir(parents=True, exist_ok=True)
    cached = work / "result.json"
    if cached.exists():
        return json.loads(cached.read_text())
    reads = load_reads(job["target"], int(job["depth"]), int(job["replicate"]))
    reference = M["followup"].seq(job["reference"])
    row = {
        **job,
        "key": slug,
        "host": platform.node(),
        "plan_sha256": plan_sha256,
        "reads_sha256": hashlib.sha256("\n".join(reads).encode()).hexdigest(),
        "reference_sha256": hashlib.sha256(reference.encode()).hexdigest(),
        "n_reads": len(reads),
        "start_unix": time.time(),
    }
    started = time.monotonic()
    try:
        if job["arm"] == "CIRR_tau025":
            result = M["run_asem"](
                reference, reads, tau=0.25, max_iterations=6, n_workers=1
            )
        elif job["arm"] == "Hybrid_read_tau025":
            result = M["run_hybrid"](
                reference,
                reads,
                align_read_fn=M["permissive_align"],
                contig_tau=0.25,
                min_anchor_len=300,
                boundary_flank=150,
                max_iterations=6,
                n_workers=1,
            )
        else:
            raise ValueError(job["arm"])
        theta = result.theta.upper()
        write_json(work / "iteration_history.json", [vars(item) for item in result.history])
        if not theta:
            row["status"] = "no_output"
        else:
            with gzip.GzipFile(work / "theta.fasta.gz", "wb", mtime=0) as handle:
                handle.write(f">{job['arm']}\n{theta}\n".encode())
            row.update(
                status="completed",
                theta_len=len(theta),
                theta_sha256=hashlib.sha256(theta.encode()).hexdigest(),
            )
            row.update(M["common"].evaluate_theta_vs_target(
                theta,
                M["followup"].seq(job["target"]),
                normalize_strand=False,
                normalize_circular_origin=False,
            ))
    except Exception as exc:
        row.update(status="error", error=repr(exc))
    if row["status"] != "completed":
        for name in ("f1", "identity_pct", "precision", "recall", "c_theta", "w_theta", "u_t"):
            row[name] = None
    row.update(runtime_s=time.monotonic() - started, finished_unix=time.time())
    write_json(cached, row)
    return row


def run(root: Path, source_root: Path, data_root: Path, workers: int) -> None:
    init(source_root, data_root)
    plan = verify_plan(root)
    lock = (root / ".runner.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    output = root / "results.jsonl"
    done: dict[str, dict] = {}
    if output.exists():
        content = output.read_bytes()
        assert not content or content.endswith(b"\n"), "torn tail requires explicit repair"
        for line in content.splitlines():
            row = json.loads(line)
            assert row["key"] not in done
            done[row["key"]] = row
    pending = [job for job in plan["jobs"] if job_id(job) not in done]
    plan_hash = sha(root / "plan.json")

    def status(stage: str) -> None:
        write_json(root / "status.json", {
            "stage": stage,
            "host": platform.node(),
            "pid": os.getpid(),
            "workers": workers,
            "finished": len(done),
            "planned": len(plan["jobs"]),
            "statuses": dict(collections.Counter(row["status"] for row in done.values())),
            "updated_unix": time.time(),
        })

    status("running")
    with output.open("a") as handle:
        for offset in range(0, len(pending), workers * 16):
            batch = pending[offset:offset + workers * 16]
            with ProcessPoolExecutor(
                max_workers=workers, initializer=init, initargs=(source_root, data_root)
            ) as pool:
                futures = [pool.submit(execute, root, plan_hash, job) for job in batch]
                for future in as_completed(futures):
                    row = future.result()
                    handle.write(json.dumps(row, sort_keys=True) + "\n")
                    handle.flush()
                    os.fsync(handle.fileno())
                    done[row["key"]] = row
                    if len(done) % 10 == 0 or len(done) == len(plan["jobs"]):
                        status("running")
            status("running")
    status("complete")


def accept(root: Path, source_root: Path, data_root: Path) -> None:
    init(source_root, data_root)
    plan = verify_plan(root)
    rows = [json.loads(line) for line in (root / "results.jsonl").read_text().splitlines()]
    expected = {job_id(job): job for job in plan["jobs"]}
    assert len(rows) == len({row["key"] for row in rows}) == len(expected)
    assert {row["key"] for row in rows} == set(expected)
    manifest = json.loads((data_root / "inputs-manifest.json").read_text())
    for name, metadata in manifest.items():
        if any(name.endswith(f"_{depth}_{rep}.json.gz") for depth in (4, 8) for rep in range(3)):
            assert sha(data_root / "inputs" / name) == metadata["cache_sha256"]
    completed = 0
    for row in rows:
        assert all(row[name] == value for name, value in expected[row["key"]].items())
        assert row["status"] in ("completed", "no_output", "error")
        reads = load_reads(row["target"], int(row["depth"]), int(row["replicate"]))
        assert row["reads_sha256"] == hashlib.sha256("\n".join(reads).encode()).hexdigest()
        if row["status"] == "completed":
            with gzip.open(root / "jobs" / row["key"] / "theta.fasta.gz", "rt") as handle:
                theta = "".join(handle.read().splitlines()[1:])
            assert hashlib.sha256(theta.encode()).hexdigest() == row["theta_sha256"]
            c, w, u = row["c_theta"], row["w_theta"], row["u_t"]
            assert abs(row["f1"] - 2 * c / (2 * c + w + u)) <= 1e-12
            assert abs(row["identity_pct"] - 100 * c / (len(theta) + u)) <= 1e-7
            completed += 1
    receipt = {
        "status": "passed",
        "planned": len(expected),
        "recorded": len(rows),
        "completed_outputs_checked": completed,
        "statuses": dict(collections.Counter(row["status"] for row in rows)),
        "all_4x8x_input_files_rehashed": True,
        "plan_sha256": sha(root / "plan.json"),
        "results_sha256": sha(root / "results.jsonl"),
        "scope": "Technical, input-lineage, output-hash, and F1-arithmetic acceptance; scientific interpretation remains separate.",
    }
    write_json(root / "acceptance.json", receipt)
    print(json.dumps(receipt, indent=2, sort_keys=True))


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--source-root", type=Path, required=True)
    parser.add_argument("--data-root", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=32)
    parser.add_argument("action", choices=("plan", "run", "accept"))
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    if args.action == "plan":
        make_plan(args.root, args.source_root, args.data_root)
    elif args.action == "run":
        run(args.root, args.source_root, args.data_root, args.workers)
    else:
        accept(args.root, args.source_root, args.data_root)


if __name__ == "__main__":
    main()
