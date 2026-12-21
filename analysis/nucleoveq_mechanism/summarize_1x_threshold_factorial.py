"""Summarize the preregistered 1X threshold factorial against accepted baselines."""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
from openpyxl import load_workbook


BASELINE_METHODS = {
    "CIRR": "C0_CIRR_tau050",
    "CIRR-Hybrid": "H0_Hybrid_read_tau050",
    "Nucleoveq": "Nucleoveq",
}
NEW_ARMS = {
    "CIRR_tau025": "C1_CIRR_tau025",
    "Hybrid_read_tau025": "Hread25_Hybrid_tau025",
}
KEYS = ["reference", "target", "divergence", "depth", "replicate"]
METRICS = ["f1", "identity_pct", "correct_pct", "wrong_pct", "missing_pct", "excess_pct", "length_ratio"]


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def add_composition(data: pd.DataFrame) -> pd.DataFrame:
    data = data.copy()
    data["target_len"] = data.c_theta + data.w_theta + data.u_t
    data["correct_pct"] = 100 * data.c_theta / data.target_len
    data["wrong_pct"] = 100 * data.w_theta / data.target_len
    data["missing_pct"] = 100 * data.u_t / data.target_len
    data["excess_pct"] = 100 * (data.theta_len - data.c_theta - data.w_theta) / data.target_len
    data["length_ratio"] = data.theta_len / data.target_len
    assert np.allclose(data.f1, 2 * data.c_theta / (data.target_len + data.c_theta), atol=1e-12)
    assert np.allclose(data.correct_pct + data.wrong_pct + data.missing_pct, 100, atol=1e-10)
    return data


def load_baselines(s12: Path) -> pd.DataFrame:
    workbook = load_workbook(s12, read_only=True, data_only=True)
    sheet = workbook["jobs"]
    rows = sheet.iter_rows(values_only=True)
    header = list(next(rows))
    fields = ["method", *KEYS, "status", "theta_len", "c_theta", "w_theta", "u_t", "f1", "identity_pct", "reads_sha256"]
    indices = {name: header.index(name) for name in fields}
    kept = []
    for row in rows:
        if row[indices["method"]] not in BASELINE_METHODS or row[indices["depth"]] != 1:
            continue
        record = {name: row[index] for name, index in indices.items()}
        record["arm"] = BASELINE_METHODS[record.pop("method")]
        kept.append(record)
    data = pd.DataFrame(kept)
    assert len(data) == 3 * 870 * 3
    assert data.status.eq("completed").all()
    return add_composition(data)


def load_new(results: Path) -> pd.DataFrame:
    rows = [json.loads(line) for line in results.read_text().splitlines()]
    data = pd.DataFrame(rows)
    assert len(data) == 2 * 870 * 3
    assert data.status.eq("completed").all()
    data["arm"] = data.arm.map(NEW_ARMS)
    assert data.arm.notna().all()
    return add_composition(data)


def matched_wide(data: pd.DataFrame) -> pd.DataFrame:
    assert not data.duplicated(["arm", *KEYS]).any()
    hashes = data.pivot(index=KEYS, columns="arm", values="reads_sha256")
    assert hashes.nunique(axis=1).eq(1).all()
    values = data.pivot(index=KEYS, columns="arm", values=METRICS)
    values.columns = [f"{metric}__{arm}" for metric, arm in values.columns]
    return values.reset_index()


def contrast_rows(wide: pd.DataFrame) -> pd.DataFrame:
    contrasts = {
        "C1_minus_C0_read_threshold_without_assembly": ("C1_CIRR_tau025", "C0_CIRR_tau050"),
        "Hread25_minus_H0_read_threshold_with_assembly": ("Hread25_Hybrid_tau025", "H0_Hybrid_read_tau050"),
        "H0_minus_C0_assembly_at_strict_read_threshold": ("H0_Hybrid_read_tau050", "C0_CIRR_tau050"),
        "Hread25_minus_C1_assembly_at_permissive_read_threshold": ("Hread25_Hybrid_tau025", "C1_CIRR_tau025"),
        "Nucleoveq_minus_H0_original_gap": ("Nucleoveq", "H0_Hybrid_read_tau050"),
        "Nucleoveq_minus_Hread25_residual_after_relaxation": ("Nucleoveq", "Hread25_Hybrid_tau025"),
        "C1_minus_Nucleoveq": ("C1_CIRR_tau025", "Nucleoveq"),
    }
    rows = []
    for scope, group in [("overall", wide), *[(tier, wide[wide.divergence.eq(tier)]) for tier in sorted(wide.divergence.unique())]]:
        pair_groups = group.groupby(["reference", "target"], sort=False)
        for name, (left, right) in contrasts.items():
            for metric in METRICS:
                job_diff = group[f"{metric}__{left}"] - group[f"{metric}__{right}"]
                pair_diff = pair_groups.apply(
                    lambda part: (part[f"{metric}__{left}"] - part[f"{metric}__{right}"]).mean(),
                    include_groups=False,
                )
                rows.append({
                    "scope": scope,
                    "contrast": name,
                    "metric": metric,
                    "left_arm": left,
                    "right_arm": right,
                    "jobs": len(job_diff),
                    "ordered_pairs": len(pair_diff),
                    "job_weighted_mean_difference": float(job_diff.mean()),
                    "equal_pair_mean_difference": float(pair_diff.mean()),
                    "pair_wins": int((pair_diff > 1e-12).sum()),
                    "pair_ties": int((pair_diff.abs() <= 1e-12).sum()),
                    "pair_losses": int((pair_diff < -1e-12).sum()),
                })
        for metric in METRICS:
            job_diff = (
                group[f"{metric}__Hread25_Hybrid_tau025"]
                - group[f"{metric}__C1_CIRR_tau025"]
                - group[f"{metric}__H0_Hybrid_read_tau050"]
                + group[f"{metric}__C0_CIRR_tau050"]
            )
            pair_diff = job_diff.groupby([group.reference, group.target]).mean()
            rows.append({
                "scope": scope,
                "contrast": "threshold_by_assembly_interaction",
                "metric": metric,
                "left_arm": "(Hread25-C1)",
                "right_arm": "(H0-C0)",
                "jobs": len(job_diff),
                "ordered_pairs": len(pair_diff),
                "job_weighted_mean_difference": float(job_diff.mean()),
                "equal_pair_mean_difference": float(pair_diff.mean()),
                "pair_wins": int((pair_diff > 1e-12).sum()),
                "pair_ties": int((pair_diff.abs() <= 1e-12).sum()),
                "pair_losses": int((pair_diff < -1e-12).sum()),
            })
    return pd.DataFrame(rows)


def arm_rows(data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for scope, group in [("overall", data), *[(tier, data[data.divergence.eq(tier)]) for tier in sorted(data.divergence.unique())]]:
        for arm, part in group.groupby("arm"):
            record = {"scope": scope, "arm": arm, "jobs": len(part), "ordered_pairs": part[["reference", "target"]].drop_duplicates().shape[0]}
            record.update({metric: float(part[metric].mean()) for metric in METRICS})
            rows.append(record)
    return pd.DataFrame(rows)


def history_rows(run_root: Path, new_data: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for record in new_data.itertuples(index=False):
        history = json.loads((run_root / "jobs" / record.key / "iteration_history.json").read_text())
        rows.append({
            "arm": record.arm,
            "reference": record.reference,
            "target": record.target,
            "divergence": record.divergence,
            "replicate": record.replicate,
            "iterations": len(history),
            "first_iteration_placed": history[0]["n_placed"],
            "first_iteration_unplaced": history[0]["n_unplaced"],
            "any_anchored_contig": any(item.get("n_contigs_anchored", 0) > 0 for item in history),
            "anchored_contigs_over_iterations": sum(item.get("n_contigs_anchored", 0) for item in history),
            "changed_iterations": sum(bool(item["theta_changed"]) for item in history),
        })
    return pd.DataFrame(rows)


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-root", type=Path, required=True)
    parser.add_argument("--s12", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    assert json.loads((args.run_root / "acceptance.json").read_text())["status"] == "passed"
    args.out.mkdir(parents=True, exist_ok=True)
    baseline = load_baselines(args.s12)
    new = load_new(args.run_root / "results.jsonl")
    data = pd.concat([baseline, new], ignore_index=True)
    assert len(data) == 5 * 870 * 3
    wide = matched_wide(data)
    assert len(wide) == 870 * 3
    arms = arm_rows(data)
    contrasts = contrast_rows(wide)
    histories = history_rows(args.run_root, new)
    arm_path = args.out / "one_x_threshold_factorial_arms.csv"
    contrast_path = args.out / "one_x_threshold_factorial_contrasts.csv"
    history_path = args.out / "one_x_threshold_factorial_histories.csv"
    arms.to_csv(arm_path, index=False)
    contrasts.to_csv(contrast_path, index=False)
    histories.to_csv(history_path, index=False)

    overall_f1 = contrasts[(contrasts.scope == "overall") & (contrasts.metric == "f1")].set_index("contrast")
    assembly_activation = histories[histories.arm.eq("Hread25_Hybrid_tau025")]
    receipt = {
        "status": "passed",
        "design": "Exact-input 2x2 threshold x assembly factorial at 1X, with accepted Nucleoveq as an external comparator.",
        "jobs": len(data),
        "exact_input_keys": len(wide),
        "ordered_pairs": 870,
        "replicates": 3,
        "headline_equal_pair_f1_differences": {
            name: float(row.equal_pair_mean_difference) for name, row in overall_f1.iterrows()
        },
        "permissive_hybrid_assembly_activation": {
            "jobs": len(assembly_activation),
            "jobs_with_any_anchored_contig": int(assembly_activation.any_anchored_contig.sum()),
            "total_anchored_contigs_over_iterations": int(assembly_activation.anchored_contigs_over_iterations.sum()),
        },
        "inference_boundary": "The factor changes are causal for these exact simulated inputs. Ordered pairs reuse species and do not constitute independent population samples. The Nucleoveq comparison remains between algorithms, not a single-factor ablation.",
        "source_sha256": {"S12_Table.xlsx": sha(args.s12), "run_results.jsonl": sha(args.run_root / "results.jsonl"), "run_acceptance.json": sha(args.run_root / "acceptance.json")},
        "outputs_sha256": {path.name: sha(path) for path in (arm_path, contrast_path, history_path)},
    }
    receipt_path = args.out / "one_x_threshold_factorial_qa.json"
    receipt_path.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    print(json.dumps(receipt, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
