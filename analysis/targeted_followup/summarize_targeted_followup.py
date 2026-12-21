"""Validate and summarize C0/C1/H0/H1 and NOVOPlasty SE33/SE23 controls."""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import statistics
from pathlib import Path

TOL = 1e-12
KEYS = ("reference", "target", "depth", "replicate", "profile")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_jsonl(path):
    return [json.loads(line) for line in Path(path).read_text().splitlines() if line.strip()]


def key(row):
    return tuple(row[name] for name in KEYS)


def classify(row):
    row = dict(row)
    if row["status"] == "error" and "no contig produced" in row.get("error", "").lower():
        row["status"] = "no_output"
    return row


def mean(values):
    return statistics.mean(values) if values else None


def paired_summary(left, right, label, profile=None, depth=None):
    a = {key(x): x for x in left if (profile is None or x["profile"] == profile) and
         (depth is None or x["depth"] == depth)}
    b = {key(x): x for x in right if (profile is None or x["profile"] == profile) and
         (depth is None or x["depth"] == depth)}
    assert set(a) == set(b)
    shared = sorted(k for k in a if a[k]["status"] == b[k]["status"] == "completed")
    result = {
        "contrast": label, "profile": profile or "pooled", "depth": depth or "pooled",
        "attempted": len(a), "left_completed": sum(x["status"] == "completed" for x in a.values()),
        "right_completed": sum(x["status"] == "completed" for x in b.values()),
        "shared_outputs": len(shared),
        "left_statuses": dict(collections.Counter(x["status"] for x in a.values())),
        "right_statuses": dict(collections.Counter(x["status"] for x in b.values())),
    }
    for metric in ("identity_pct", "f1", "c_theta", "w_theta", "u_t"):
        differences = [a[k][metric] - b[k][metric] for k in shared]
        pair_groups = collections.defaultdict(list)
        for item, difference in zip(shared, differences):
            pair_groups[item[:2]].append(difference)
        pair_means = [mean(values) for values in pair_groups.values()]
        result[metric] = {
            "mean_pair_weighted_difference": mean(pair_means),
            "min_job_difference": min(differences) if differences else None,
            "max_job_difference": max(differences) if differences else None,
            "higher_jobs": sum(value > TOL for value in differences),
            "tied_jobs": sum(abs(value) <= TOL for value in differences),
            "lower_jobs": sum(value < -TOL for value in differences),
            "pair_count": len(pair_groups),
        }
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--host-p", type=Path, required=True)
    parser.add_argument("--host-m", type=Path, required=True)
    parser.add_argument("--h1", type=Path, required=True)
    parser.add_argument("--h1-acceptance", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    baseline = [classify(x) for x in load_jsonl(args.baseline) if x.get("stage") == "noise"]
    controls = [classify(x) for x in load_jsonl(args.host_p) + load_jsonl(args.host_m)]
    h1 = [classify(x) for x in load_jsonl(args.h1)]
    assert json.loads(args.h1_acceptance.read_text())["status"] == "passed"

    arms = {
        "C0": [x for x in baseline if x["method"] == "ASEM"],
        "H0": [x for x in baseline if x["method"] == "ASEM_Hybrid"],
        "N33": [x for x in baseline if x["method"] == "NOVOPlasty"],
        "C1": [x for x in controls if x["method"] == "CIRR" and x["variant"] == "tau025"],
        "N23": [x for x in controls if x["method"] == "NOVOPlasty" and x["variant"] == "SE23"],
        "H1": h1,
    }
    for name, rows in arms.items():
        assert len(rows) == len({key(x) for x in rows}) == 288, (name, len(rows))
    expected = set(map(key, arms["C0"]))
    assert all(set(map(key, rows)) == expected for rows in arms.values())
    for item in expected:
        hashes = {next(x for x in rows if key(x) == item)["reads_sha256"] for rows in arms.values()}
        assert len(hashes) == 1, item

    contrasts = [("C1-C0", "C1", "C0"), ("H0-C0", "H0", "C0"),
                 ("H1-C0", "H1", "C0"), ("H0-H1", "H0", "H1"),
                 ("H0-C1", "H0", "C1"), ("N23-N33", "N23", "N33")]
    summaries = []
    for label, left, right in contrasts:
        summaries.append(paired_summary(arms[left], arms[right], label))
        for profile in ("clean", "novaseq"):
            summaries.append(paired_summary(arms[left], arms[right], label, profile=profile))
            for depth in (1, 2, 4, 8):
                summaries.append(paired_summary(arms[left], arms[right], label, profile=profile, depth=depth))

    args.out.mkdir(parents=True, exist_ok=True)
    unified = []
    for arm, rows in arms.items():
        for row in rows:
            unified.append(dict(row, analysis_arm=arm))
    unified.sort(key=lambda x: (x["analysis_arm"],) + key(x))
    with (args.out / "targeted-followup-results.jsonl").open("w") as handle:
        for row in unified:
            handle.write(json.dumps(row, sort_keys=True) + "\n")
    with (args.out / "contrast-summary.csv").open("w", newline="") as handle:
        fields = ["contrast", "profile", "depth", "attempted", "left_completed", "right_completed",
                  "shared_outputs", "metric", "mean_pair_weighted_difference", "min_job_difference",
                  "max_job_difference", "higher_jobs", "tied_jobs", "lower_jobs", "pair_count"]
        writer = csv.DictWriter(handle, fieldnames=fields); writer.writeheader()
        for summary in summaries:
            for metric in ("identity_pct", "f1", "c_theta", "w_theta", "u_t"):
                writer.writerow({name: summary.get(name) for name in fields} |
                                {"metric": metric} | summary[metric])
    from openpyxl import Workbook, load_workbook
    from openpyxl.styles import Font, PatternFill
    workbook = Workbook()
    readme = workbook.active; readme.title = "README"
    for row in [
        ("S13 Table", "Targeted threshold and NOVOPlasty k-mer follow-up"),
        ("Scope", "12 prespecified ordered pairs; clean/NovaSeq; 1/2/4/8X; three replicates"),
        ("Arms", "C0 tau_r=.50; C1 tau_r=.25; H0 tau_r=.50/tau_c=.25; H1 tau_r=.50/tau_c=.50; NOVO SE k33/k23"),
        ("Design chronology", "C0/H0/N33 reuse the accepted sequencing-error control; C1/N23 came from the fixed 2026-11-03 plan 69f6cf59...f296d; H1 came from the separate fixed 2026-11-05 plan f553b8cc...c41ac7f"),
        ("Registration", "Retrospective six-arm synthesis; C1/N23 outcomes predated the H1 contrast plan"),
        ("Primary outcome", "Alignment-wide identity; F1 secondary; availability and composition retained"),
        ("Inference", "Descriptive equal-pair effects; shared species prevent independent-pair population inference"),
        ("Tie tolerance", str(TOL)),
    ]: readme.append(row)
    jobs_sheet = workbook.create_sheet("job_outcomes")
    job_fields = ["analysis_arm", *KEYS, "variant", "stage", "plan_sha256", "source_manifest_sha256",
                  "status", "f1", "identity_pct", "precision", "recall",
                  "c_theta", "w_theta", "u_t", "theta_len", "theta_sha256", "reads_sha256", "runtime_s"]
    jobs_sheet.append(job_fields)
    for row in unified: jobs_sheet.append([row.get(name) for name in job_fields])
    summary_sheet = workbook.create_sheet("contrasts")
    summary_fields = ["contrast", "profile", "depth", "attempted", "left_completed", "right_completed",
                      "shared_outputs", "metric", "mean_pair_weighted_difference", "min_job_difference",
                      "max_job_difference", "higher_jobs", "tied_jobs", "lower_jobs", "pair_count"]
    summary_sheet.append(summary_fields)
    for summary in summaries:
        for metric in ("identity_pct", "f1", "c_theta", "w_theta", "u_t"):
            record = {name: summary.get(name) for name in summary_fields} | {"metric": metric} | summary[metric]
            summary_sheet.append([record.get(name) for name in summary_fields])
    for sheet in workbook:
        sheet.freeze_panes = "A2"; sheet.auto_filter.ref = sheet.dimensions
        for cell in sheet[1]:
            cell.font = Font(bold=True, color="FFFFFF"); cell.fill = PatternFill("solid", fgColor="264653")
    workbook.save(args.out / "S13_Table.xlsx")
    check = load_workbook(args.out / "S13_Table.xlsx", read_only=True, data_only=True)
    assert check["job_outcomes"].max_row - 1 == 1728
    receipt = {
        "status": "passed", "arms": {name: {"attempted": len(rows),
            "statuses": dict(collections.Counter(x["status"] for x in rows))} for name, rows in arms.items()},
        "contrasts": summaries, "tie_tolerance": TOL,
        "input_policy": "Exact same accepted S8 clean/NovaSeq read lists for every arm.",
        "estimand": "Descriptive equal-pair mean difference among shared outputs; technical replicates averaged within ordered pair and displayed profile/depth stratum.",
        "limitations": ["Selected ordered pairs reuse species and are not independent population draws.",
                        "Conditional accuracy and output availability are reported separately.",
                        "H1 changes contig acceptance only; equal numeric thresholds do not equalize read/contig specificity."],
        "source_sha256": {"baseline": sha(args.baseline), "host_p": sha(args.host_p),
                          "host_m": sha(args.host_m), "h1": sha(args.h1),
                          "h1_acceptance": sha(args.h1_acceptance), "analysis": sha(__file__)},
    }
    (args.out / "targeted-followup-summary.json").write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    hashes = {path.name: sha(path) for path in args.out.iterdir() if path.is_file()}
    (args.out / "files-sha256.json").write_text(json.dumps(hashes, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": "passed", "rows": len(unified), "summaries": len(summaries)}))


if __name__ == "__main__":
    main()
