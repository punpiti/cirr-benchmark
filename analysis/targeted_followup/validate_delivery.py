"""Validate targeted-follow-up lineage and the rebuilt coauthor documents."""
from __future__ import annotations

from pathlib import Path as _SupportingPath
import sys as _supporting_sys
_supporting_sys.path.insert(0, str(_SupportingPath(__file__).resolve().parents[1]))
from supporting_inputs import historical_workbook

import hashlib
import json
import re
import subprocess
import zipfile
from pathlib import Path

import pymupdf

ROOT = Path(__file__).resolve().parents[2]
PROJECT = ROOT.parent
RUN = Path("/home/benchmark/research-work/targeted-followup-20261105")
BUILD = Path("/tmp/targeted-followup-20261105")
RESULTS = ROOT / "analysis/targeted_followup/results"


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def command(*args: str) -> str:
    return subprocess.run(args, check=True, text=True, capture_output=True).stdout


def validate_science() -> dict:
    expected_sources = {
        RUN / "collected/baseline-results.jsonl": "9f753edb9d465d43dbb13ada0a5e1b6b6b80ea465942004f59b02ff9b23851fa",
        RUN / "collected/host-p-results.jsonl": "28ca1cc7a1eab1566f8b2eb3f26711a602818302be3b70f11825e8700d46c4ea",
        RUN / "collected/host-m-results.jsonl": "903989d5ca257a9c91331d7922de7584252e0d7b093971c095ad814ca9d1b6b2",
        RUN / "host-p-run/results.jsonl": "d6530172e6237f123e41f822a18e8cd500c238f2f65cac9753802655226b67eb",
        RUN / "host-p-run/plan.json": "f553b8cc59ec8baffe54c8bc7a4b0236763442a3756c12e73475127f5c41ac7f",
    }
    for path, expected in expected_sources.items():
        assert sha(path) == expected, path
    acceptance = json.loads((RUN / "host-p-run/acceptance.json").read_text())
    bridge = json.loads((RUN / "host-p-run/bridge-acceptance.json").read_text())
    assert acceptance == {
        "all_parent_inputs_rehashed": True,
        "output_hashes_checked": 288,
        "plan_sha256": expected_sources[RUN / "host-p-run/plan.json"],
        "planned": 288,
        "recorded": 288,
        "results_sha256": expected_sources[RUN / "host-p-run/results.jsonl"],
        "scope": "Technical and arithmetic acceptance; scientific interpretation is separate.",
        "status": "passed",
        "statuses": {"completed": 288},
    }
    assert bridge["status"] == "passed" and bridge["rows"] == 4
    summary = json.loads((RESULTS / "targeted-followup-summary.json").read_text())
    expected_statuses = {
        "C0": {"completed": 288}, "C1": {"completed": 288},
        "H0": {"completed": 288}, "H1": {"completed": 288},
        "N23": {"completed": 82, "no_output": 206},
        "N33": {"completed": 66, "no_output": 222},
    }
    assert {arm: data["statuses"] for arm, data in summary["arms"].items()} == expected_statuses
    assert all(data["attempted"] == 288 for data in summary["arms"].values())
    rows = [json.loads(line) for line in (RESULTS / "targeted-followup-results.jsonl").read_text().splitlines()]
    assert len(rows) == 1728
    assert len({(r["analysis_arm"], r["reference"], r["target"], r["depth"], r["replicate"], r["profile"]) for r in rows}) == 1728
    pooled = {x["contrast"]: x for x in summary["contrasts"] if x["profile"] == x["depth"] == "pooled"}
    expected_identity = {
        "C1-C0": 4.840660129030059, "H0-C0": 3.5180652205033836,
        "H1-C0": 0.992607104401421, "H0-H1": 2.5254581161019622,
        "H0-C1": -1.3225949085266753, "N23-N33": 4.302491008566707,
    }
    for contrast, value in expected_identity.items():
        assert abs(pooled[contrast]["identity_pct"]["mean_pair_weighted_difference"] - value) < 1e-12
    with zipfile.ZipFile(RESULTS / "S13_Table.xlsx") as book:
        assert book.testzip() is None
    assert sha(RESULTS / "S13_Table.xlsx") == sha(historical_workbook('S13_Table.xlsx'))
    receipt = {
        "status": "passed",
        "scope": "Lineage, exact input/result hashes, terminal counts, key arithmetic, and S13 integrity; interpretation remains author judgment.",
        "p8": {"workers": 32, "planned": 288, "recorded": 288, "statuses": {"completed": 288}},
        "arms": summary["arms"],
        "pooled_identity_percentage_point_differences": expected_identity,
        "source_sha256": {str(path): digest for path, digest in expected_sources.items()},
        "result_files_sha256": {path.name: sha(path) for path in sorted(RESULTS.iterdir()) if path.is_file()},
        "s13_supporting_sha256": sha(historical_workbook('S13_Table.xlsx')),
        "inference_boundary": summary["estimand"],
        "limitations": summary["limitations"],
    }
    out = ROOT / "provenance/targeted-followup-scientific-qa-20261105.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    return receipt


def validate_documents() -> dict:
    specs = {
        "manuscript-short.pdf": (12, ["targeted threshold follow-up", "4.84, 3.52, and 0.99 percentage points", "S13 Table"]),
        "manuscript-full.pdf": (19, ["targeted threshold follow-up", "4.84, 3.52, and 0.99 percentage points", "S13 Table"]),
        "supporting/S1_Text.pdf": (13, ["targeted threshold results", "1,728", "S13 Table"]),
    }
    records = {}
    for name, (pages, phrases) in specs.items():
        path = ROOT / name
        command("qpdf", "--check", str(path))
        doc = pymupdf.open(path)
        assert len(doc) == pages
        text = "\n".join(page.get_text() for page in doc)
        normalized = re.sub(r"\s+", " ", text)
        assert all(phrase.lower() in normalized.lower() for phrase in phrases), (name, phrases)
        assert not re.search(r"\?\?|PLACEHOLDER|RESULTS PENDING|awaiting.*merge", text, re.I)
        reference_heading = re.compile(r"R\s*E\s*F\s*E\s*R\s*E\s*N\s*C\s*E\s*S", re.I)
        reference_pages = [page.number for page in doc if reference_heading.search(page.get_text())]
        assert reference_pages and reference_pages[-1] >= len(doc) - 3
        for page in doc:
            for x0, y0, x1, y1, *_ in page.get_text("words"):
                assert x0 >= -1 and y0 >= -1 and x1 <= page.rect.width + 1 and y1 <= page.rect.height + 1
        records[name] = {"sha256": sha(path), "pages": len(doc), "out_of_page_words": 0, "qpdf": "passed"}
    logs = {
        "manuscript-short.pdf": BUILD / "manuscript-short.log",
        "manuscript-full.pdf": BUILD / "manuscript-full.log",
        "supporting/S1_Text.pdf": BUILD / "supporting/S1_Text.log",
    }
    forbidden = re.compile(r"undefined references|undefined citations|multiply defined|Overfull|Fatal error|Emergency stop", re.I)
    for name, path in logs.items():
        assert not forbidden.search(path.read_text(errors="replace")), name
        records[name]["final_log_sha256"] = sha(path)
    receipt = {
        "status": "passed",
        "pdfs": records,
        "checks": ["qpdf structure", "final LaTeX logs", "page bounds", "placeholders", "targeted-result text", "References placement"],
        "build_root": str(BUILD),
        "scientific_qa": "provenance/targeted-followup-scientific-qa-20261105.json",
    }
    out = ROOT / "provenance/targeted-followup-document-qa-20261105.json"
    out.write_text(json.dumps(receipt, indent=2, sort_keys=True) + "\n")
    return receipt


if __name__ == "__main__":
    science = validate_science()
    documents = validate_documents()
    print(json.dumps({"status": "passed", "arms": len(science["arms"]), "pdfs": len(documents["pdfs"])}))
