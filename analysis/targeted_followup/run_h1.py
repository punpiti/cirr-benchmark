"""Run the prespecified Hybrid contig-threshold 0.50 arm on accepted S8 inputs.

The parent robustness-control campaign is read-only. Plans are immutable, terminal outcomes
are never score-selected or silently retried, and target truth is used only by
the established evaluator after a method output exists.
"""
from __future__ import annotations

import argparse
import collections
import fcntl
import gzip
import hashlib
import importlib.util
import json
import os
import platform
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"

M = {}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def write_json(path, value):
    path = Path(path)
    tmp = path.with_suffix(path.suffix + ".tmp")
    with tmp.open("w") as handle:
        json.dump(value, handle, indent=2, sort_keys=True)
        handle.write("\n")
        handle.flush()
        os.fsync(handle.fileno())
    tmp.replace(path)


def jid(job):
    return hashlib.sha256(json.dumps(job, sort_keys=True).encode()).hexdigest()[:24]


def init(root, parent):
    root, parent = Path(root), Path(parent)
    spec = importlib.util.spec_from_file_location("accepted_revision", parent / "code/run_revision.py")
    revision = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(revision)
    revision.init(parent)
    M.update(root=root, parent=parent, revision=revision)


def verify(root, parent):
    root, parent = Path(root), Path(parent)
    plan = json.loads((root / "plan.json").read_text())
    assert sha(root / "code/run_h1.py") == plan["runner_sha256"]
    for rel, expected in plan["parent_sha256"].items():
        assert sha(parent / rel) == expected, rel
    return plan


def make_plan(root, parent):
    root, parent = Path(root), Path(parent)
    assert not (root / "plan.json").exists(), "existing immutable plan retained"
    init(root, parent)
    old_plan = json.loads((parent / "plan.json").read_text())
    jobs = []
    for divergence, reference, target in old_plan["pairs"]:
        for depth in (1, 2, 4, 8):
            for replicate in range(3):
                for profile in ("clean", "novaseq"):
                    jobs.append(dict(stage="H1", method="ASEM_Hybrid", variant="contig050",
                                     divergence=divergence, reference=reference, target=target,
                                     depth=depth, replicate=replicate, profile=profile,
                                     orientation="mixed"))
    assert len(jobs) == 288 and len({jid(job) for job in jobs}) == 288
    parent_pins = {
        "code/run_revision.py": sha(parent / "code/run_revision.py"),
        "plan.json": sha(parent / "plan.json"),
        "inputs_manifest.json": sha(parent / "inputs_manifest.json"),
        "frozen-followup/followup_snapshot.json": sha(parent / "frozen-followup/followup_snapshot.json"),
        "results.jsonl": sha(parent / "results.jsonl"),
        "acceptance.json": sha(parent / "acceptance.json"),
    }
    write_json(root / "plan.json", {
        "created_unix": time.time(),
        "jobs": jobs,
        "runner_sha256": sha(root / "code/run_h1.py"),
        "parent_sha256": parent_pins,
        "settings": {"read_tau": 0.50, "contig_tau": 0.50, "max_iterations": 6,
                     "workers_per_job": 1, "tie_tolerance": 1e-12},
        "scope": "Targeted post-hoc H1 follow-up on the 12 prespecified S8 pairs; all 288 clean/noisy outcomes retained.",
        "constraints": ["No target truth supplied to the method", "No truth-based setting selection",
                        "No silent retry or outcome replacement", "Same accepted input lists and evaluator as H0"],
    })


def reads_and_reference(parent, job):
    revision = M["revision"]
    return revision.dataset(parent, job), revision.reference_sequence(job["reference"])


def execute(job, arm):
    root, parent, revision = M["root"], M["parent"], M["revision"]
    slug = jid(dict(job, arm=arm))
    work = root / ("bridge" if arm == "H0" else "jobs") / slug
    work.mkdir(parents=True, exist_ok=True)
    cached = work / "result.json"
    if cached.exists():
        return json.loads(cached.read_text())
    reads, reference = reads_and_reference(parent, job)
    row = dict(job, arm=arm, key=slug, host=platform.node(),
               reads_sha256=hashlib.sha256("\n".join(reads).encode()).hexdigest(),
               n_reads=len(reads), reference_sha256=hashlib.sha256(reference.encode()).hexdigest(),
               plan_sha256=sha(root / "plan.json"), start_unix=time.time())
    started = time.monotonic()
    try:
        kwargs = {} if arm == "H0" else {"contig_tau": 0.50}
        result = revision.M["hybrid"](reference, reads, align_read_fn=revision.M["align"],
                                       max_iterations=6, n_workers=1, **kwargs)
        theta = result.theta.upper()
        write_json(work / "iteration_history.json", [vars(item) for item in result.history])
        if not theta:
            row["status"] = "no_output"
        else:
            with gzip.open(work / "theta.fasta.gz", "wt") as handle:
                handle.write(">theta\n" + theta + "\n")
            row.update(status="completed", theta_len=len(theta),
                       theta_sha256=hashlib.sha256(theta.encode()).hexdigest())
            row.update(revision.M["common"].evaluate_theta_vs_target(
                theta, revision.M["fu"].seq(job["target"]),
                normalize_strand=False, normalize_circular_origin=False))
    except Exception as exc:
        row.update(status="error", error=repr(exc))
    if row["status"] != "completed":
        row.update({name: None for name in ("f1", "identity_pct", "precision", "recall", "c_theta", "w_theta", "u_t")})
    row.update(runtime_s=time.monotonic() - started, finished_unix=time.time())
    write_json(cached, row)
    return row


def bridge(root, parent):
    plan = verify(root, parent)
    jobs = plan["jobs"]
    selected = [jobs[0], jobs[23], jobs[-24], jobs[-1]]
    rows = [execute(job, "H0") for job in selected]
    baseline = [json.loads(line) for line in (Path(parent) / "results.jsonl").read_text().splitlines()]
    lookup = {(x["method"], x["reference"], x["target"], x["depth"], x["replicate"], x["profile"]): x
              for x in baseline if x["stage"] == "noise"}
    for row in rows:
        old = lookup[("ASEM_Hybrid", row["reference"], row["target"], row["depth"], row["replicate"], row["profile"])]
        assert row["reads_sha256"] == old["reads_sha256"]
        assert row["status"] == old["status"]
        if row["status"] == "completed":
            for name in ("theta_sha256", "theta_len", "f1", "identity_pct", "precision", "recall"):
                assert row[name] == old[name], (name, row[name], old[name])
    write_json(Path(root) / "bridge-acceptance.json", {"status": "passed", "rows": len(rows),
               "baseline_results_sha256": sha(Path(parent) / "results.jsonl"),
               "scope": "Default H0 equivalence only; not a scientific result."})


def run(root, parent, workers):
    plan = verify(root, parent)
    assert json.loads((Path(root) / "bridge-acceptance.json").read_text())["status"] == "passed"
    lock = (Path(root) / ".runner.lock").open("a")
    fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    output = Path(root) / "results.jsonl"
    done = {}
    if output.exists():
        data = output.read_bytes()
        assert not data or data.endswith(b"\n"), "torn result tail"
        for line in data.splitlines():
            row = json.loads(line)
            assert row["key"] not in done
            done[row["key"]] = row
    pending = [job for job in plan["jobs"] if jid(dict(job, arm="H1")) not in done]
    def status(stage):
        write_json(Path(root) / "status.json", {"stage": stage, "pid": os.getpid(), "host": platform.node(),
                   "finished": len(done), "planned": len(plan["jobs"]),
                   "statuses": dict(collections.Counter(x["status"] for x in done.values())),
                   "updated_unix": time.time(), "workers": workers})
    status("running")
    with output.open("a") as handle, ProcessPoolExecutor(workers, initializer=init, initargs=(root, parent)) as pool:
        futures = [pool.submit(execute, job, "H1") for job in pending]
        for future in as_completed(futures):
            row = future.result()
            handle.write(json.dumps(row, sort_keys=True) + "\n")
            handle.flush(); os.fsync(handle.fileno())
            done[row["key"]] = row
            status("running")
    status("complete")


def accept(root, parent):
    plan = verify(root, parent)
    rows = [json.loads(line) for line in (Path(root) / "results.jsonl").read_text().splitlines()]
    expected = {jid(dict(job, arm="H1")): job for job in plan["jobs"]}
    assert len(rows) == len({x["key"] for x in rows}) == 288
    assert {x["key"] for x in rows} == set(expected)
    parent_manifest = json.loads((Path(parent) / "inputs_manifest.json").read_text())
    for name, expected_hash in parent_manifest.items():
        assert sha(Path(parent) / "inputs" / name) == expected_hash
    outputs = 0
    for row in rows:
        job = expected[row["key"]]
        assert all(row[name] == value for name, value in job.items())
        reads = M["revision"].dataset(Path(parent), job)
        assert row["reads_sha256"] == hashlib.sha256("\n".join(reads).encode()).hexdigest()
        assert row["status"] in ("completed", "no_output", "error", "timeout")
        if row["status"] == "completed":
            with gzip.open(Path(root) / "jobs" / row["key"] / "theta.fasta.gz", "rt") as handle:
                theta = "".join(handle.read().splitlines()[1:])
            assert hashlib.sha256(theta.encode()).hexdigest() == row["theta_sha256"]
            c, w, u = row["c_theta"], row["w_theta"], row["u_t"]
            assert abs(row["f1"] - 2*c/(2*c+w+u)) <= 1e-12
            outputs += 1
    receipt = {"status": "passed", "planned": 288, "recorded": len(rows),
               "statuses": dict(collections.Counter(x["status"] for x in rows)),
               "output_hashes_checked": outputs, "all_parent_inputs_rehashed": True,
               "results_sha256": sha(Path(root) / "results.jsonl"),
               "plan_sha256": sha(Path(root) / "plan.json"),
               "scope": "Technical and arithmetic acceptance; scientific interpretation is separate."}
    write_json(Path(root) / "acceptance.json", receipt)
    print(json.dumps(receipt, sort_keys=True))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--parent", type=Path, required=True)
    parser.add_argument("action", choices=("plan", "bridge", "run", "accept"))
    parser.add_argument("--workers", type=int, default=32)
    args = parser.parse_args()
    args.root.mkdir(parents=True, exist_ok=True)
    if args.action == "plan": make_plan(args.root, args.parent)
    else:
        init(args.root, args.parent)
        if args.action == "bridge": bridge(args.root, args.parent)
        elif args.action == "run": run(args.root, args.parent, args.workers)
        else: accept(args.root, args.parent)


if __name__ == "__main__":
    main()
