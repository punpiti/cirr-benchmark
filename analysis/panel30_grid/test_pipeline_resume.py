"""Regression checks for accepted-phase reuse after a reboot."""
import csv
import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import run_pipeline as pipeline


class ResumeTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)

    def accepted(self, name, filename, expected, keys):
        output = self.root / name
        output.mkdir()
        with (output / filename).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=[*keys, "status", "f1"])
            writer.writeheader()
            for i in range(expected):
                writer.writerow({**dict.fromkeys(keys, str(i)), "status": "completed", "f1": "0.9"})
        receipt = pipeline.validate(output / filename, expected, keys, {"completed"})
        (output / "acceptance.json").write_text(json.dumps(receipt))
        return output, receipt

    def test_missing_receipt_requires_runner(self):
        self.assertIsNone(pipeline.accepted_checkpoint(self.root, "results.csv", 1, ("method",)))

    def test_verified_receipt_reused(self):
        output, receipt = self.accepted("runtime", "results.csv", 1, ("method",))
        self.assertEqual(pipeline.accepted_checkpoint(output, "results.csv", 1, ("method",)), receipt)

    def test_changed_results_refused(self):
        output, _ = self.accepted("runtime", "results.csv", 1, ("method",))
        path = output / "results.csv"
        path.write_text(path.read_text().replace("0.9", "0.8"))
        with self.assertRaisesRegex(ValueError, "accepted results changed"):
            pipeline.accepted_checkpoint(output, "results.csv", 1, ("method",))

    def test_resume_goes_directly_to_frozen_panel_worker(self):
        (self.root / "snapshot").mkdir()
        (self.root / "snapshot.json").write_text(json.dumps({
            "input_sha256": {}, "source_sha256": {}, "bench_commit": "test"}))
        for name, filename, expected, keys in [
            ("runtime", "runtime_results.csv", 108, ("method", "reference", "target", "depth", "replicate")),
            ("read_length", "results.csv", 189, ("method", "reference", "target", "length_condition", "replicate")),
            ("real_reads", "results.csv", 144, ("method", "reference", "depth", "replicate")),
        ]:
            self.accepted(name, filename, expected, keys)
        with patch.object(sys, "argv", ["pipeline", "--root", str(self.root)]), \
                patch.object(pipeline.subprocess, "run", return_value=subprocess.CompletedProcess([], 23)) as run:
            with self.assertRaises(SystemExit) as stopped:
                pipeline.main()
        self.assertEqual(stopped.exception.code, 23)
        run.assert_called_once()
        self.assertEqual(run.call_args.args[0][2], str(
            self.root / "snapshot/analysis/panel30_grid/run_panel30_grid.py"))
        state = json.loads((self.root / "pipeline_status.json").read_text())
        self.assertEqual(set(state["completed_phases"]), {"runtime", "read_length", "real_reads"})


if __name__ == "__main__":
    unittest.main()
