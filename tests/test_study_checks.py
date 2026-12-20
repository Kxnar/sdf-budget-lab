"""Study checks must survive optimisation and preserve failed runs."""

import json
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

# isort: split
from hashing import sha
from study_run import run_study


class StudyChecks(unittest.TestCase):
    def test_optimised_verifier_rejects_bad_metric_and_hash(self):
        # A fresh interpreter also exercises optimisation of the imported modules.
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp)
            (folder / "metrics.csv").write_text("changed")
            (folder / "SHA256SUMS.json").write_text(json.dumps({"metrics.csv": "wrong"}))
            for check, marker in [
                ('close(1.0, 2.0, "wrong metric")', "wrong metric"),
                ("hashes(Path(sys.argv[1]))", "metrics.csv"),
            ]:
                with self.subTest(check=check):
                    code = (
                        "import sys\n"
                        "from pathlib import Path\n"
                        "from tail_evidence import close, hashes\n"
                        f"{check}\n"
                    )
                    result = subprocess.run(
                        [sys.executable, "-O", "-c", code, tmp],
                        cwd=ROOT / "scripts/tail",
                        capture_output=True,
                        text=True,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn("AssertionError", result.stderr)
                    self.assertIn(marker, result.stderr)

    def test_partial_run_is_recorded_and_cannot_be_overwritten(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            exe = root / "benchmark"
            exe.write_text("test executable")
            out = root / "run"
            snapshot = root / "run-source"

            def fail(command, check):
                self.assertFalse(check)
                self.assertEqual(
                    command, [str(exe.resolve()), "--out", str(out.resolve()), "--smoke"]
                )
                self.assertTrue((snapshot / "SHA256SUMS.json").is_file())
                out.mkdir()
                (out / "partial").write_text("data")
                return subprocess.CompletedProcess(command, 3)

            with patch("study_run.subprocess") as process:
                run = process.run
                run.side_effect = fail
                args = out, exe, "tail-protocol.md", ["--smoke"]
                self.assertEqual(run_study(*args), 3)
                self.assertEqual((out / "EXIT_CODE").read_text(), "3")
                for folder, name in [(snapshot, "benchmark"), (out, "partial"), (out, "EXIT_CODE")]:
                    manifest = json.loads((folder / "SHA256SUMS.json").read_text())
                    self.assertEqual(manifest[name], sha(folder / name))
                with self.assertRaises(ValueError):
                    run_study(*args)
                run.assert_called_once()
