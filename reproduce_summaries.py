"""Recompute the headline summaries of the article from the per-job records.

Standard library only. Run from the archive root:

    python3 reproduce_summaries.py

1. Main benchmark: reads records/main_grid/jobs_ten_methods.csv.gz (208,800 jobs) and
   jobs_trinity_nucleoveq.csv.gz (20,880 jobs). For every scoreable output it checks
   that the recorded F1 equals 2C/(2C+W+U) from the recorded correct (C), incorrect (W)
   and missing (U) base counts, then prints attempts, scoreable outputs and mean identity
   and F1 over scoreable outputs for each of the eleven methods (S1 Table, sheet overall).
2. NA07000 sequenced reads: reads records/na07000/seven_methods_jobs.csv (336 jobs) and
   prints mean identity and F1 against the curated truth (primary mask) by starting
   reference, method and depth (S3 Table, sheet empirical; Table 2 of the article).

No benchmark job is re-executed.
"""
import csv
import gzip
import io
import sys
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "records"


def rows(path):
    raw = path.read_bytes()
    if path.suffix == ".gz":
        raw = gzip.decompress(raw)
    return csv.DictReader(io.StringIO(raw.decode("utf-8")))


def num(value):
    return None if value in (None, "") else float(value)


def main_grid():
    stats = defaultdict(lambda: [0, 0, 0.0, 0.0])
    worst = 0.0
    for name, expected in [("jobs_ten_methods.csv.gz", 208800), ("jobs_trinity_nucleoveq.csv.gz", 20880)]:
        n = 0
        for r in rows(ROOT / "main_grid" / name):
            n += 1
            s = stats[r["method"]]
            s[0] += 1
            f1 = num(r.get("f1"))
            if f1 is None:
                continue
            c, w, u = (num(r[k]) for k in ("c_theta", "w_theta", "u_t"))
            worst = max(worst, abs((2 * c / (2 * c + w + u) if 2 * c + w + u else 0.0) - f1))
            s[1] += 1
            s[2] += f1
            s[3] += num(r["identity_pct"])
        if n != expected:
            sys.exit(f"{name}: expected {expected} jobs, found {n}")
    print("Main benchmark (870 ordered pairs x 8 depths x 3 replicates per method)")
    print(f"{'method':<20}{'attempted':>10}{'outputs':>10}{'identity %':>12}{'F1':>9}")
    for method, (a, o, f, i) in sorted(stats.items(), key=lambda kv: -(kv[1][2] / kv[1][1] if kv[1][1] else 0)):
        print(f"{method:<20}{a:>10}{o:>10}{(f'{i / o:.2f}' if o else '-'):>12}{(f'{f / o:.4f}' if o else '-'):>9}")
    print(f"Jobs {sum(s[0] for s in stats.values())}; scoreable outputs {sum(s[1] for s in stats.values())}; "
          f"largest |recorded F1 - 2C/(2C+W+U)| {worst:.1e}")
    if worst > 1e-9:
        sys.exit("Recorded F1 disagrees with the base counts")


def na07000():
    cells = defaultdict(lambda: [0, 0, 0.0, 0.0])
    for r in rows(ROOT / "na07000" / "seven_methods_jobs.csv"):
        c = cells[(r["reference"], r["method"], int(float(r["depth"])))]
        c[0] += 1
        if r["status"] == "completed":
            c[1] += 1
            c[2] += num(r["truth_primary_identity_pct"])
            c[3] += num(r["truth_primary_f1"])
    print("\nNA07000 sequenced reads, primary truth mask: identity % / F1 (outputs of attempts)")
    methods = sorted({k[1] for k in cells})
    for ref in sorted({k[0] for k in cells}):
        print(ref)
        print(f"  {'method':<14}" + "".join(f"{f'{d}X':>22}" for d in (1, 2, 4, 8)))
        for m in methods:
            out = []
            for d in (1, 2, 4, 8):
                a, o, i, f = cells[(ref, m, d)]
                out.append(f"{i / o:6.2f} / {f / o:.4f} ({o}/{a})" if o else f"{'-':>14} ({o}/{a})")
            print(f"  {m:<14}" + "".join(f"{x:>22}" for x in out))
    print(f"Attempts {sum(c[0] for c in cells.values())}; scoreable outputs {sum(c[1] for c in cells.values())}")


if __name__ == "__main__":
    main_grid()
    na07000()
