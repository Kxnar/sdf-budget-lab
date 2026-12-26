"""CPU benchmark invariants, with no wall-clock performance expectations."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts" / "common"))
from script_paths import ROOT

# isort: split
from compare_queries import compare
from compare_revisions import timing_lock
from cpu_bench import METHODS, SHAPES, schedule, shape_args, summary, validate_config
from hashing import sha


def observations():
    # Equal marginal medians, but paired changes are +100, +100, +100 and -87.5%.
    return [
        dict(
            round=index,
            side=side,
            method=method,
            budget=1024,
            bytes=900,
            checksum=-1,
            mae=0.01,
            predictions_sha256="a" * 64,
            build_ms=1 if side == "baseline" else 0.5,
            query_ns=2**index if side == "baseline" else 2 ** ((index + 1) % 4),
        )
        for index, side, methods in schedule(4, True)
        for method in methods
    ]


class CpuBench(unittest.TestCase):
    def test_lock_released_after_failure(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "shared" / "bench.lock"
            with self.assertRaisesRegex(ValueError, "measurement failed"), timing_lock(path):
                self.assertTrue(path.is_dir())
                raise ValueError("measurement failed")
            self.assertFalse(path.exists())

    @unittest.skipUnless(os.name == "posix", "flock requires POSIX")
    def test_existing_lock_file(self):
        import fcntl

        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "bench.lock"
            with path.open("w") as other:
                with timing_lock(path), self.assertRaises(BlockingIOError):
                    fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
                fcntl.flock(other, fcntl.LOCK_EX | fcntl.LOCK_NB)
                self.assertTrue(path.is_file())

    def test_batch_controls_use_matched_layout_and_order(self):
        rows = compare(
            dict(
                baseline=[1] * 4,
                serial=[2] * 4,
                batch=[1, 3, 1, 3],
                baseline_samples=[4] * 4,
                serial_samples=[8] * 4,
                samples=[2] * 4,
            )
        )
        results = {(r["mode"], r["control"]): r for r in rows}
        self.assertEqual(results["samples", "baseline_samples"]["paired_pct"], -50)
        self.assertEqual(results["samples", "serial_samples"]["paired_pct"], -75)
        batch = results["batch", "serial"]
        self.assertEqual(batch["forward_pct"], -50)
        self.assertEqual(batch["reverse_pct"], 50)
        self.assertEqual(batch["wins"], 2)

    def test_balanced_order(self):
        runs = list(schedule(4, True))
        self.assertEqual([side[0] for _, side, _ in runs], list("bccbbccb"))
        self.assertEqual(
            [order for _, _, order in runs[::2]], [order for _, _, order in runs[1::2]]
        )
        for position in range(len(METHODS)):
            self.assertCountEqual([order[position] for _, _, order in schedule(4, False)], METHODS)

    def test_ratios_are_paired_before_aggregation(self):
        text = summary(observations(), 4, 1024, True)
        self.assertEqual(text.count("100.000 [53.125, 100.000]"), 4)
        self.assertEqual(text.count("-50.000 [-50.000, -50.000]"), 4)

    def test_invalid_configuration(self):
        for rounds, budget in [(0, 1024), (6, 1024), (4, 511), (4, 131073)]:
            with self.subTest(rounds=rounds, budget=budget), self.assertRaises(AssertionError):
                validate_config(rounds, budget)
        with self.assertRaises(AssertionError):
            validate_config(4, 1024, shape="unknown")
        for feature in (0.004, 0.26, float("nan")):
            with self.subTest(feature=feature), self.assertRaises(AssertionError):
                validate_config(4, 1024, shape="torus", feature=feature)

    def test_shape_args_backward_compatibility(self):
        self.assertEqual(shape_args("torus", 0.04), [])
        self.assertEqual(shape_args("thin_box", 0.04), ["thin_box", "0.04"])
        self.assertEqual(shape_args("torus", 0.02), ["torus", "0.02"])
        text = summary(observations(), 4, 1024, True, shape="thin_box", feature=0.04)
        self.assertTrue(text.startswith("Thin box (f=0.04) | 1024 byte cap"))
        self.assertEqual(len(SHAPES), 4)

    def test_bad_or_unpaired_observations(self):
        for field, value in [
            ("round", 1),
            ("side", "baseline"),
            ("method", "adaptive"),
            ("budget", 2048),
            ("bytes", 1025),
            ("bytes", 899),
            ("checksum", 1),
            ("mae", float("nan")),
            ("predictions_sha256", "b" * 64),
            ("build_ms", 0),
            ("query_ns", float("inf")),
        ]:
            rows = observations()
            rows[4][field] = value
            with self.subTest(field=field, value=value), self.assertRaises(AssertionError):
                summary(rows, 4, 1024, True)
        rows = observations()
        for broken in (rows[:-1], rows + rows[:1]):
            with self.assertRaises(ValueError):
                summary(broken, 4, 1024, True)

    @unittest.skipUnless(
        os.environ.get("SDF_CPU_BENCH_EXE"), "Set SDF_CPU_BENCH_EXE for native runs"
    )
    def test_native_pair_and_report(self):
        exe = Path(os.environ["SDF_CPU_BENCH_EXE"]).resolve()
        driver = [sys.executable, "-O", ROOT / "scripts/cpu/cpu_bench.py"]
        with tempfile.TemporaryDirectory() as tmp:
            folder = Path(tmp) / "pair"
            command = [*driver, "run", folder, "--exe", exe, "--baseline", exe, "--rounds", "4"]
            run = subprocess.run(command, capture_output=True, check=True)
            self.assertIn(b"Identical binaries", run.stderr)
            manifest = json.loads((folder / "manifest.json").read_text())
            self.assertEqual(manifest["binaries"]["candidate"]["sha256"], sha(exe))
            raw = folder / "observations.jsonl"
            self.assertEqual(len(raw.read_bytes().splitlines()), 32)
            self.assertNotEqual(subprocess.run(command, capture_output=True).returncode, 0)
            report = [*driver, "report", folder]
            result = folder / "summary.txt"
            result.unlink()
            self.assertEqual(subprocess.check_output(report), run.stdout)
            self.assertIn("paired %", result.read_text(encoding="utf-8"))
            for path in (raw, folder / "inputs/queries.bin"):
                original = path.read_bytes()
                path.write_bytes(original[:-1])
                self.assertNotEqual(subprocess.run(report, capture_output=True).returncode, 0)
                path.write_bytes(original)

            matrix_dir = Path(tmp) / "matrix"
            matrix_cmd = [
                *driver,
                "matrix",
                matrix_dir,
                "--exe",
                exe,
                "--baseline",
                exe,
                "--shapes",
                "torus,thin_box",
                "--budgets",
                "8192",
                "--rounds",
                "4",
            ]
            subprocess.run(matrix_cmd, capture_output=True, check=True)
            csv_lines = (matrix_dir / "matrix_summary.csv").read_text(encoding="utf-8").splitlines()
            self.assertEqual(len(csv_lines), 1 + 2 * len(METHODS))
