"""Unit tests for allocation gain diagnostics, Gittins convex hull, and bounds evidence."""

import csv
import json
import random
import sys
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/common"))
from script_paths import ROOT as SCRIPT_ROOT

# isort: split
from allocation_bounds import (
    analyze_tree_gains,
    compute_convex_hull,
    quantiles_iqr,
)
from hashing import sha


def make_full_octree(depth: int) -> tuple[list[float], list[int]]:
    """Build a full octree skeleton matching CandidateTree's DFS-preorder layout."""
    losses: list[float] = [0.0]
    first_children: list[int] = [0]

    def build(node: int, level: int) -> None:
        if level == depth:
            return
        first = len(losses)
        first_children[node] = first
        losses.extend([0.0] * 8)
        first_children.extend([0] * 8)
        for c in range(8):
            build(first + c, level + 1)

    build(0, 0)
    return losses, first_children


def exhaustive_depth2_opt(losses: list[float], first_children: list[int], cap: int) -> float:
    """Enumerate all 257 ancestor-closed prunings of a depth-2 octree."""
    best = losses[0]
    if cap == 0:
        return best
    root_first = first_children[0]
    for mask in range(256):
        splits = 1
        loss = 0.0
        for c in range(8):
            child = root_first + c
            if mask & (1 << c):
                splits += 1
                sub_first = first_children[child]
                loss += sum(losses[sub_first : sub_first + 8])
            else:
                loss += losses[child]
        if splits <= cap and loss < best:
            best = loss
    return best


class AllocationBoundsTests(unittest.TestCase):
    def test_malformed_trees(self):
        for node, first_child in [(1, 1), (2, 1), (2, 10), (2, 0), (2, -1), (2, 72)]:
            with self.subTest(node=node, first_child=first_child):
                losses, first = make_full_octree(2)
                first[node] = first_child
                with self.assertRaises(AssertionError):
                    compute_convex_hull(losses, first)
        for loss in [float("nan"), float("inf"), sys.float_info.max]:
            losses, first = make_full_octree(1)
            losses[1] = losses[2] = loss
            with self.assertRaises(AssertionError):
                analyze_tree_gains(losses, first)

    def test_depth_zero_tree(self):
        losses, first = make_full_octree(0)
        losses[0] = 3.5
        diag = analyze_tree_gains(losses, first)
        hull = compute_convex_hull(losses, first)
        self.assertEqual(diag.internal_nodes, 0)
        self.assertTrue(diag.is_monotone_nonincreasing)
        self.assertEqual(hull.blocks, [])
        self.assertTrue(hull.is_exact_breakpoint(0))
        self.assertTrue(hull.is_exact_breakpoint(4))
        self.assertAlmostEqual(hull.lower_bound(4), 3.5)
        self.assertAlmostEqual(hull.integrality_gap_bound(4), 0.0)

    def test_unlock_trap_condensation(self):
        losses, first = make_full_octree(3)
        losses[0] = 100.0
        a = first[0]
        b = a + 1
        deep = first[a]
        losses[a] = 10.0
        losses[b] = 9.0
        losses[deep] = 11.0
        losses[first[b]] = 5.0
        losses[first[first[b]]] = 5.0

        diag = analyze_tree_gains(losses, first)
        self.assertFalse(diag.is_monotone_nonincreasing)
        self.assertGreaterEqual(diag.negative_gain_nodes, 1)
        self.assertGreaterEqual(diag.increasing_gain_edges, 1)
        self.assertAlmostEqual(diag.max_upward_jump, 12.0)

        hull = compute_convex_hull(losses, first)
        self.assertGreaterEqual(hull.max_block_size, 2)
        self.assertTrue(hull.is_exact_breakpoint(3))
        self.assertAlmostEqual(hull.lower_bound(3), 9.0)
        self.assertFalse(hull.is_exact_breakpoint(2))
        self.assertAlmostEqual(hull.lower_bound(2), 14.0)
        self.assertAlmostEqual(hull.integrality_gap_bound(2), 5.0)

    def test_random_depth2_against_exhaustive(self):
        rng = random.Random(20261225)
        _, first = make_full_octree(2)
        for _ in range(25):
            losses = [float(rng.randint(0, 30)) for _ in range(len(first))]
            hull = compute_convex_hull(losses, first)
            for i in range(1, len(hull.blocks)):
                self.assertLessEqual(
                    hull.blocks[i].average_gain, hull.blocks[i - 1].average_gain + 1e-12
                )
            for cap in range(11):
                opt = exhaustive_depth2_opt(losses, first, cap)
                lb = hull.lower_bound(cap)
                self.assertLessEqual(lb, opt + 1e-11)
                if hull.is_exact_breakpoint(cap):
                    self.assertAlmostEqual(lb, opt, places=10)
                self.assertLessEqual(opt - lb, hull.integrality_gap_bound(cap) + 1e-11)

    def test_monotone_tree_has_unit_blocks_and_tight_bound(self):
        losses, first = make_full_octree(2)
        root_first = first[0]
        # Construct exact integer gains with g(child) <= g(root) including exact ties.
        child_gains = [20.0, 20.0, 15.0, 10.0, 8.0, 4.0, 1.0, 0.0]
        for c in range(8):
            child = root_first + c
            sub = first[child]
            for j in range(8):
                losses[sub + j] = 1.0
            losses[child] = 8.0 + child_gains[c]
        losses[0] = sum(losses[root_first : root_first + 8]) + 20.0

        diag = analyze_tree_gains(losses, first)
        hull = compute_convex_hull(losses, first)
        self.assertTrue(diag.is_monotone_nonincreasing)
        self.assertEqual(diag.increasing_gain_edges, 0)
        self.assertEqual(diag.max_upward_jump, 0.0)
        self.assertEqual(hull.max_block_size, 1)
        for cap in range(10):
            opt = exhaustive_depth2_opt(losses, first, cap)
            self.assertTrue(hull.is_exact_breakpoint(cap))
            self.assertAlmostEqual(hull.lower_bound(cap), opt, places=10)

    def test_sharp_integrality_gap_equality(self):
        losses, first = make_full_octree(3)
        c1 = first[0]
        c2 = first[c1]
        losses[0] = 90.0
        losses[c1] = 90.0
        losses[c2] = 90.0
        hull = compute_convex_hull(losses, first)
        self.assertEqual(len(hull.blocks), 1)
        self.assertEqual(hull.blocks[0].size, 3)
        self.assertAlmostEqual(hull.lower_bound(2), 30.0)
        self.assertAlmostEqual(hull.integrality_gap_bound(2), 60.0)
        self.assertAlmostEqual(hull.lower_bound(3), 0.0)

    def test_quantiles_iqr(self):
        med, q1, q3, iqr = quantiles_iqr([1.0, 2.0, 3.0, 4.0, 5.0])
        self.assertEqual(med, 3.0)
        self.assertEqual(q1, 2.0)
        self.assertEqual(q3, 4.0)
        self.assertEqual(iqr, 2.0)

    def test_published_bounds_evidence_invariants(self):
        evidence_dir = SCRIPT_ROOT / "docs/allocation-bounds"
        checksums = json.loads((evidence_dir / "SHA256SUMS.json").read_text(encoding="utf-8"))
        expected_files = {
            "v1_tree_diagnostics.csv",
            "v1_budget_audit.csv",
            "stress_summary.csv",
            "stress_failures.csv",
            "timing_summary.csv",
        }
        self.assertEqual(set(checksums.keys()), expected_files)
        for name, expected_sha in checksums.items():
            self.assertEqual(sha(evidence_dir / name), expected_sha, f"Checksum mismatch: {name}")

        with (evidence_dir / "v1_tree_diagnostics.csv").open(newline="", encoding="utf-8") as f:
            v1_trees = list(csv.DictReader(f))
        self.assertEqual(len(v1_trees), 54)
        self.assertEqual(sum(int(r["increasing_gain_edges"]) for r in v1_trees), 2)

        with (evidence_dir / "v1_budget_audit.csv").open(newline="", encoding="utf-8") as f:
            v1_audit = list(csv.DictReader(f))
        self.assertEqual(len(v1_audit), 216)
        self.assertEqual(sum(int(r["greedy_certified_exact"]) for r in v1_audit), 216)
        self.assertEqual(sum(int(r["is_exact_breakpoint"]) for r in v1_audit), 216)

        with (evidence_dir / "stress_failures.csv").open(newline="", encoding="utf-8") as f:
            failures = list(csv.DictReader(f))
        self.assertGreater(len(failures), 0)
        for row in failures:
            lb = float(row["lagrangian_lb"])
            exact = float(row["exact_loss"])
            greedy = float(row["greedy_best_loss"])
            gittins = float(row["gittins_loss"])
            tol = 1e-9 * (1.0 + abs(exact))
            self.assertLessEqual(lb, exact + tol)
            self.assertGreater(greedy, exact + 1e-12)
            self.assertGreaterEqual(gittins + tol, exact)

        with (evidence_dir / "timing_summary.csv").open(newline="", encoding="utf-8") as f:
            timing = list(csv.DictReader(f))
        self.assertEqual(len(timing), 48)
        for row in timing:
            med = float(row["median_ms"])
            q1 = float(row["q1_ms"])
            q3 = float(row["q3_ms"])
            iqr = float(row["iqr_ms"])
            self.assertGreater(med, 0.0)
            self.assertLessEqual(q1, med + 1e-12)
            self.assertLessEqual(med, q3 + 1e-12)
            self.assertAlmostEqual(iqr, q3 - q1, places=10)


if __name__ == "__main__":
    unittest.main()
