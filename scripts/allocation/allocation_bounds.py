"""Post-evaluation bounds audit, geometric stress verifier, and timing summarizer."""

import argparse
import csv
import heapq
import io
import json
import math
import statistics
import subprocess
import sys
import tempfile
import zipfile
from dataclasses import dataclass
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT

# isort: split
from hashing import sha
from verification import require


@dataclass
class TreeGainDiagnostics:
    internal_nodes: int
    negative_gain_nodes: int
    increasing_gain_edges: int
    max_upward_jump: float
    max_ancestor_deficit: float
    total_positive_upward_defect: float
    is_monotone_nonincreasing: bool
    gains: list[float]


@dataclass
class HullBlock:
    root: int
    size: int
    cumulative_splits: int
    gain: float
    average_gain: float
    cumulative_loss: float
    nodes: list[int]


@dataclass
class ConvexHull:
    root_loss: float
    internal_nodes: int
    max_block_size: int
    merges: int
    heap_pops: int
    blocks: list[HullBlock]

    def lower_bound(self, splits: int) -> float:
        if splits <= 0 or not self.blocks:
            return self.root_loss
        if splits >= self.blocks[-1].cumulative_splits:
            return self.blocks[-1].cumulative_loss
        lo, hi = 0, len(self.blocks) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if self.blocks[mid].cumulative_splits < splits:
                lo = mid + 1
            else:
                hi = mid
        blk = self.blocks[lo]
        if blk.cumulative_splits == splits:
            return blk.cumulative_loss
        prev_k = 0 if lo == 0 else self.blocks[lo - 1].cumulative_splits
        prev_loss = self.root_loss if lo == 0 else self.blocks[lo - 1].cumulative_loss
        return prev_loss - float(splits - prev_k) * blk.average_gain

    def is_exact_breakpoint(self, splits: int) -> bool:
        if splits <= 0 or not self.blocks or splits >= self.blocks[-1].cumulative_splits:
            return True
        lo, hi = 0, len(self.blocks) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if self.blocks[mid].cumulative_splits < splits:
                lo = mid + 1
            else:
                hi = mid
        return self.blocks[lo].cumulative_splits == splits

    def integrality_gap_bound(self, splits: int) -> float:
        if splits <= 0 or not self.blocks or splits >= self.blocks[-1].cumulative_splits:
            return 0.0
        lo, hi = 0, len(self.blocks) - 1
        while lo < hi:
            mid = (lo + hi) // 2
            if self.blocks[mid].cumulative_splits < splits:
                lo = mid + 1
            else:
                hi = mid
        blk = self.blocks[lo]
        if blk.cumulative_splits == splits:
            return 0.0
        prev_k = 0 if lo == 0 else self.blocks[lo - 1].cumulative_splits
        return float(splits - prev_k) * blk.average_gain


def analyze_tree_gains(
    losses: list[float], first_children: list[int], tol: float = 1e-12
) -> TreeGainDiagnostics:
    """Compute marginal split gains and non-monotonicity diagnostics for a rooted octree."""
    n = len(losses)
    require(n > 0 and len(first_children) == n, "Invalid tree arrays")
    require(math.isfinite(tol) and tol >= 0.0, "Invalid tolerance")

    parents = [-1] * n
    gains = [0.0] * n
    internal_nodes = 0
    for v in range(n):
        require(v == 0 or parents[v] != -1, "Disconnected candidate node")
        require(math.isfinite(losses[v]), "Non-finite candidate loss")
        first = first_children[v]
        require(type(first) is int, "Invalid child index")
        if not first:
            continue
        require(v < first and first + 8 <= n, "Invalid candidate child index")
        internal_nodes += 1
        child_sum = 0.0
        for c in range(8):
            require(parents[first + c] == -1, "Multiple candidate parents")
            parents[first + c] = v
            child_sum += losses[first + c]
        gains[v] = losses[v] - child_sum
        require(math.isfinite(gains[v]), "Non-finite candidate gain")

    negative_gain_nodes = 0
    increasing_gain_edges = 0
    max_upward_jump = 0.0
    total_positive_upward_defect = 0.0
    for v in range(n):
        if not first_children[v]:
            continue
        if gains[v] < -tol:
            negative_gain_nodes += 1
        p = parents[v]
        if p != -1:
            diff = gains[v] - gains[p]
            if diff > tol:
                increasing_gain_edges += 1
            if diff > max_upward_jump:
                max_upward_jump = diff
            if diff > 0.0:
                total_positive_upward_defect += diff

    max_ancestor_deficit = 0.0
    if first_children[0]:
        stack = [(0, math.inf)]
        while stack:
            v, min_anc = stack.pop()
            if min_anc < math.inf:
                deficit = gains[v] - min_anc
                if deficit > max_ancestor_deficit:
                    max_ancestor_deficit = deficit
            next_min = min(min_anc, gains[v])
            first = first_children[v]
            for c in range(8):
                child = first + c
                if first_children[child]:
                    stack.append((child, next_min))

    return TreeGainDiagnostics(
        internal_nodes=internal_nodes,
        negative_gain_nodes=negative_gain_nodes,
        increasing_gain_edges=increasing_gain_edges,
        max_upward_jump=max_upward_jump,
        max_ancestor_deficit=max_ancestor_deficit,
        total_positive_upward_defect=total_positive_upward_defect,
        is_monotone_nonincreasing=(increasing_gain_edges == 0),
        gains=gains,
    )


def compute_convex_hull(losses: list[float], first_children: list[int]) -> ConvexHull:
    """Run Horn (1972) / Sidney (1975) rooted-tree supernode condensation in O(N log N)."""
    diag = analyze_tree_gains(losses, first_children, tol=0.0)
    n = len(losses)
    parents = [-1] * n
    for v in range(n):
        first = first_children[v]
        if first:
            for c in range(8):
                parents[first + c] = v

    if diag.internal_nodes == 0:
        return ConvexHull(losses[0], 0, 0, 0, 0, [])

    dsu_parent = list(range(n))
    dsu_size = [1] * n
    block_top = list(range(n))
    block_sum = list(diag.gains)
    block_count = [1] * n
    block_head = list(range(n))
    block_tail = list(range(n))
    next_node = [-1] * n
    block_version = [0] * n
    active = [bool(first_children[v]) for v in range(n)]
    selected = [False] * n

    def find_rep(x: int) -> int:
        root = x
        while dsu_parent[root] != root:
            root = dsu_parent[root]
        while dsu_parent[x] != root:
            nxt = dsu_parent[x]
            dsu_parent[x] = root
            x = nxt
        return root

    heap = []
    for v in range(n):
        if first_children[v]:
            heapq.heappush(heap, (-diag.gains[v], v, v, 0))

    blocks: list[HullBlock] = []
    max_block_size = 0
    merges = 0
    heap_pops = 0
    cum_splits = 0
    cum_gain = 0.0

    while heap:
        neg_avg, top_key, rep, ver = heapq.heappop(heap)
        if not active[rep] or block_version[rep] != ver:
            continue
        heap_pops += 1
        if block_sum[rep] <= 0.0:
            break
        top_node = block_top[rep]
        if top_node == 0 or selected[parents[top_node]]:
            active[rep] = False
            nodes = []
            u = block_head[rep]
            while u != -1:
                nodes.append(u)
                selected[u] = True
                u = next_node[u]
            gain = block_sum[rep]
            size = block_count[rep]
            cum_splits += size
            cum_gain += gain
            require(math.isfinite(losses[0] - cum_gain), "Non-finite hull loss")
            max_block_size = max(max_block_size, size)
            blocks.append(
                HullBlock(
                    root=top_node,
                    size=size,
                    cumulative_splits=cum_splits,
                    gain=gain,
                    average_gain=gain / float(size),
                    cumulative_loss=losses[0] - cum_gain,
                    nodes=nodes,
                )
            )
        else:
            c_rep = rep
            p_rep = find_rep(parents[top_node])
            p_top = block_top[p_rep]
            merged_sum = block_sum[p_rep] + block_sum[c_rep]
            require(math.isfinite(merged_sum), "Non-finite block gain")
            merged_count = block_count[p_rep] + block_count[c_rep]
            merged_head = block_head[p_rep]
            merged_tail = block_tail[c_rep]
            next_node[block_tail[p_rep]] = block_head[c_rep]

            if dsu_size[p_rep] < dsu_size[c_rep]:
                new_rep, old_rep = c_rep, p_rep
            else:
                new_rep, old_rep = p_rep, c_rep
            dsu_parent[old_rep] = new_rep
            dsu_size[new_rep] += dsu_size[old_rep]
            active[old_rep] = False
            active[new_rep] = True
            block_top[new_rep] = p_top
            block_sum[new_rep] = merged_sum
            block_count[new_rep] = merged_count
            block_head[new_rep] = merged_head
            block_tail[new_rep] = merged_tail
            block_version[new_rep] += 1
            merges += 1
            heapq.heappush(
                heap,
                (-merged_sum / float(merged_count), p_top, new_rep, block_version[new_rep]),
            )

    return ConvexHull(losses[0], diag.internal_nodes, max_block_size, merges, heap_pops, blocks)


def read_csv_text(text: str) -> list[dict[str, str]]:
    return list(csv.DictReader(io.StringIO(text)))


def write_csv(path: Path, rows: list[dict]) -> None:
    require(bool(rows), f"Refusing to write empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


def audit_allocation_v1(
    evidence_zip: Path, out_dir: Path, exe: Path | None = None
) -> dict[str, object]:
    """Read-only post-evaluation audit of all 54 trees and 216 cases in allocation-v1."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(evidence_zip, "r") as zf:
        config = json.loads(zf.read("config.json").decode("utf-8"))
        cases = read_csv_text(zf.read("cases.csv").decode("utf-8"))
        paired = read_csv_text(zf.read("paired_gaps.csv").decode("utf-8"))

        paired_by_key = {}
        for row in paired:
            key = (row["case"], int(row["seed"]), int(row["budget"]))
            paired_by_key.setdefault(key, {})[row["method"]] = row

        tree_rows = []
        budget_rows = []
        cpp_checked = 0

        for case in cases:
            case_id = case["id"]
            split = case["split"]
            for seed in config["seeds"]:
                cand_name = f"candidates/{case_id}_{seed}.csv"
                cand_bytes = zf.read(cand_name)
                cand_rows = read_csv_text(cand_bytes.decode("utf-8"))
                losses = [float(r["loss"]) for r in cand_rows]
                first_children = [int(r["first_child"]) for r in cand_rows]

                diag = analyze_tree_gains(losses, first_children, tol=1e-12)
                hull = compute_convex_hull(losses, first_children)

                # Verify non-increasing hull slopes.
                for i in range(1, len(hull.blocks)):
                    require(
                        hull.blocks[i].average_gain <= hull.blocks[i - 1].average_gain + 1e-12,
                        f"Non-monotone hull slopes on {case_id}_{seed}",
                    )

                tree_rows.append(
                    {
                        "case": case_id,
                        "split": split,
                        "seed": seed,
                        "internal_nodes": diag.internal_nodes,
                        "negative_gain_nodes": diag.negative_gain_nodes,
                        "increasing_gain_edges": diag.increasing_gain_edges,
                        "max_upward_jump": diag.max_upward_jump,
                        "max_ancestor_deficit": diag.max_ancestor_deficit,
                        "total_positive_upward_defect": diag.total_positive_upward_defect,
                        "is_monotone": int(diag.is_monotone_nonincreasing),
                        "hull_blocks": len(hull.blocks),
                        "max_block_size": hull.max_block_size,
                        "hull_merges": hull.merges,
                    }
                )

                # Cross-check C++ vs Python on all non-monotone trees and development seed 0.
                cpp_by_budget = {}
                if exe is not None and (
                    not diag.is_monotone_nonincreasing or (split == "development" and seed == 0)
                ):
                    with tempfile.TemporaryDirectory() as tmp:
                        tmp_csv = Path(tmp) / f"{case_id}_{seed}.csv"
                        tmp_csv.write_bytes(cand_bytes)
                        budgets_arg = ",".join(str(b) for b in config["budgets"])
                        out = subprocess.check_output(
                            [
                                str(exe),
                                "--mode",
                                "audit-csv",
                                "--csv",
                                str(tmp_csv),
                                "--budgets",
                                budgets_arg,
                            ],
                            text=True,
                        )
                        for crow in read_csv_text(out):
                            cpp_by_budget[int(crow["budget"])] = crow
                        cpp_checked += 1

                for budget in config["budgets"]:
                    cap = min(
                        diag.internal_nodes,
                        (budget - config["field_object_bytes"] - config["node_bytes"])
                        // (8 * config["node_bytes"]),
                    )
                    methods = paired_by_key[(case_id, seed, budget)]
                    exact_loss = float(methods["exact"]["fit_sse"])
                    greedy_loss = float(methods["greedy_best"]["fit_sse"])
                    lb = hull.lower_bound(cap)
                    is_bp = hull.is_exact_breakpoint(cap)
                    int_bound = hull.integrality_gap_bound(cap)

                    tol = 1e-10 * (1.0 + abs(exact_loss))
                    require(
                        lb <= exact_loss + tol, f"LB exceeded exact on {case_id}_{seed}_{budget}"
                    )
                    if is_bp:
                        require(
                            abs(lb - exact_loss) <= tol,
                            f"Breakpoint LB mismatch on {case_id}_{seed}_{budget}",
                        )
                    require(
                        exact_loss - lb <= int_bound + tol,
                        f"Integrality bound violated on {case_id}_{seed}_{budget}",
                    )

                    if budget in cpp_by_budget:
                        crow = cpp_by_budget[budget]
                        require(int(crow["max_block_size"]) == hull.max_block_size)
                        require(int(crow["hull_merges"]) == hull.merges)
                        require(int(crow["increasing_gain_edges"]) == diag.increasing_gain_edges)
                        require(abs(float(crow["lagrangian_lb"]) - lb) <= 1e-11 * (1.0 + abs(lb)))
                        require(
                            abs(float(crow["gittins_loss"]) - exact_loss)
                            <= 1e-10 * (1.0 + abs(exact_loss))
                        )

                    cert_gap = max(0.0, greedy_loss - lb)
                    budget_rows.append(
                        {
                            "case": case_id,
                            "split": split,
                            "seed": seed,
                            "budget": budget,
                            "split_cap": cap,
                            "exact_loss": exact_loss,
                            "greedy_best_loss": greedy_loss,
                            "lagrangian_lb": lb,
                            "is_exact_breakpoint": int(is_bp),
                            "integrality_gap_bound": int_bound,
                            "greedy_cert_gap": cert_gap,
                            "greedy_certified_exact": int(cert_gap <= 1e-10 * (1.0 + exact_loss)),
                            "max_block_size": hull.max_block_size,
                        }
                    )

    write_csv(out_dir / "v1_tree_diagnostics.csv", tree_rows)
    write_csv(out_dir / "v1_budget_audit.csv", budget_rows)

    summary = {
        "trees": len(tree_rows),
        "cases": len(budget_rows),
        "monotone_trees": sum(r["is_monotone"] for r in tree_rows),
        "non_monotone_trees": sum(1 - r["is_monotone"] for r in tree_rows),
        "total_negative_gain_nodes": sum(r["negative_gain_nodes"] for r in tree_rows),
        "total_increasing_gain_edges": sum(r["increasing_gain_edges"] for r in tree_rows),
        "trees_max_block_size_gt_1": sum(r["max_block_size"] > 1 for r in tree_rows),
        "max_block_size_overall": max(r["max_block_size"] for r in tree_rows),
        "exact_breakpoints": sum(r["is_exact_breakpoint"] for r in budget_rows),
        "greedy_certified_exact": sum(r["greedy_certified_exact"] for r in budget_rows),
        "max_cert_gap": max(r["greedy_cert_gap"] for r in budget_rows),
        "cpp_cross_checked_trees": cpp_checked,
    }
    return summary


def summarize_stress(stress_csv: Path, out_dir: Path) -> dict[str, object]:
    """Verify invariants on geometric stress outputs and write compact summaries."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with stress_csv.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    require(bool(rows), "Empty stress CSV")

    # Verify mathematical invariants on every row.
    for r in rows:
        exact = float(r["exact_loss"])
        greedy = float(r["greedy_best_loss"])
        gittins = float(r["gittins_loss"])
        lb = float(r["lagrangian_lb"])
        int_bound = float(r["integrality_gap_bound"])
        tol = 1e-9 * (1.0 + abs(exact))

        require(lb <= exact + tol, f"LB > exact in {r['case_id']} {r['objective']} {r['budget']}")
        require(greedy + tol >= exact, f"Greedy < exact in {r['case_id']}")
        require(gittins + tol >= exact, f"Gittins < exact in {r['case_id']}")
        require(exact - lb <= int_bound + tol, f"Integrality bound exceeded in {r['case_id']}")
        require(
            gittins - lb <= int_bound + tol,
            f"Gittins exceeded integrality bound in {r['case_id']}",
        )
        if int(r["is_exact_breakpoint"]) == 1:
            require(abs(lb - exact) <= tol, f"Breakpoint LB mismatch in {r['case_id']}")
            require(abs(gittins - exact) <= tol, f"Breakpoint Gittins mismatch in {r['case_id']}")
        if int(r["is_monotone"]) == 1:
            require(
                float(r["greedy_gap"]) <= tol, f"Monotone tree had greedy gap in {r['case_id']}"
            )

    groups: dict[tuple[str, int], list[dict[str, str]]] = {}
    for r in rows:
        groups.setdefault((r["objective"], int(r["depth"])), []).append(r)

    summary_rows = []
    for (objective, depth), subset in sorted(groups.items()):
        trees = {
            (r["case_id"], int(r["seed"])): (
                int(r["is_monotone"]),
                int(r["max_block_size"]),
                int(r["increasing_gain_edges"]),
            )
            for r in subset
        }
        gap_tol = 1e-12
        greedy_fail = [r for r in subset if float(r["greedy_gap"]) > gap_tol]
        gittins_fail = [r for r in subset if float(r["gittins_gap"]) > gap_tol]
        la2_fail = [r for r in subset if float(r["lookahead_2_gap"]) > gap_tol]
        la4_fail = [r for r in subset if float(r["lookahead_4_gap"]) > gap_tol]
        la8_fail = [r for r in subset if float(r["lookahead_8_gap"]) > gap_tol]

        sum_greedy_gap = sum(float(r["greedy_gap"]) for r in subset)
        sum_gittins_gap = sum(float(r["gittins_gap"]) for r in subset)
        sum_la2_gap = sum(float(r["lookahead_2_gap"]) for r in subset)
        sum_la4_gap = sum(float(r["lookahead_4_gap"]) for r in subset)
        sum_la8_gap = sum(float(r["lookahead_8_gap"]) for r in subset)

        def closure(alg_sum: float) -> float | str:
            if sum_greedy_gap <= 1e-12:
                return ""
            return (sum_greedy_gap - alg_sum) / sum_greedy_gap

        summary_rows.append(
            {
                "objective": objective,
                "depth": depth,
                "trees": len(trees),
                "non_monotone_trees": sum(1 - v[0] for v in trees.values()),
                "trees_max_block_gt_1": sum(v[1] > 1 for v in trees.values()),
                "max_block_size": max(v[1] for v in trees.values()),
                "budget_cases": len(subset),
                "exact_breakpoints": sum(int(r["is_exact_breakpoint"]) for r in subset),
                "greedy_suboptimal_cases": len(greedy_fail),
                "la2_suboptimal_cases": len(la2_fail),
                "la4_suboptimal_cases": len(la4_fail),
                "la8_suboptimal_cases": len(la8_fail),
                "gittins_suboptimal_cases": len(gittins_fail),
                "max_greedy_gap": max(float(r["greedy_gap"]) for r in subset),
                "max_greedy_rel_gap": max(float(r["greedy_rel_gap"]) for r in subset),
                "max_gittins_gap": max(float(r["gittins_gap"]) for r in subset),
                "sum_greedy_gap": sum_greedy_gap,
                "sum_gittins_gap": sum_gittins_gap,
                "la2_gap_closure": closure(sum_la2_gap),
                "la4_gap_closure": closure(sum_la4_gap),
                "la8_gap_closure": closure(sum_la8_gap),
                "gittins_gap_closure": closure(sum_gittins_gap),
            }
        )

    write_csv(out_dir / "stress_summary.csv", summary_rows)

    failures = [r for r in rows if float(r["greedy_gap"]) > 1e-12]
    failures.sort(
        key=lambda r: (r["objective"], -float(r["greedy_rel_gap"]), -float(r["greedy_gap"]))
    )
    compact_failures = [
        {
            "case_id": r["case_id"],
            "shape": r["shape"],
            "feature": r["feature"],
            "shifted": r["shifted"],
            "depth": r["depth"],
            "sampling": r["sampling"],
            "objective": r["objective"],
            "budget": r["budget"],
            "split_cap": r["split_cap"],
            "increasing_gain_edges": r["increasing_gain_edges"],
            "max_upward_jump": r["max_upward_jump"],
            "max_block_size": r["max_block_size"],
            "is_exact_breakpoint": r["is_exact_breakpoint"],
            "lagrangian_lb": r["lagrangian_lb"],
            "exact_loss": r["exact_loss"],
            "greedy_best_loss": r["greedy_best_loss"],
            "lookahead_2_loss": r["lookahead_2_loss"],
            "lookahead_4_loss": r["lookahead_4_loss"],
            "lookahead_8_loss": r["lookahead_8_loss"],
            "gittins_loss": r["gittins_loss"],
            "greedy_gap": r["greedy_gap"],
            "greedy_rel_gap": r["greedy_rel_gap"],
            "gittins_gap": r["gittins_gap"],
        }
        for r in failures
    ]
    if compact_failures:
        write_csv(out_dir / "stress_failures.csv", compact_failures)

    return {
        "total_rows": len(rows),
        "total_greedy_failures": len(failures),
        "by_objective": {
            obj: sum(1 for r in failures if r["objective"] == obj)
            for obj in ["sse", "sse_sign", "wrong_sign", "cvar_excess"]
        },
        "summary_rows": summary_rows,
    }


def quantiles_iqr(values: list[float]) -> tuple[float, float, float, float]:
    ordered = sorted(values)
    n = len(ordered)
    require(n >= 1, "Empty timing list")
    med = statistics.median(ordered)
    if n == 1:
        return med, med, med, 0.0
    qs = statistics.quantiles(ordered, n=4, method="inclusive")
    return med, qs[0], qs[2], qs[2] - qs[0]


def summarize_timing(timing_csv: Path, out_dir: Path) -> list[dict]:
    """Aggregate interleaved runtime scaling measurements into median and IQR."""
    out_dir.mkdir(parents=True, exist_ok=True)
    with timing_csv.open(newline="", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    require(bool(rows), "Empty timing CSV")

    grouped: dict[tuple[int, int, int, int, int, str], list[dict[str, str]]] = {}
    for r in rows:
        key = (
            int(r["depth"]),
            int(r["nodes"]),
            int(r["internal_nodes"]),
            int(r["budget"]),
            int(r["split_cap"]),
            r["method"],
        )
        grouped.setdefault(key, []).append(r)

    exact_medians: dict[tuple[int, int], float] = {}
    for (depth, _nodes, _internal, budget, _cap, method), subset in grouped.items():
        if method == "exact_dp":
            exact_medians[(depth, budget)] = statistics.median(
                float(r["seconds"]) * 1000.0 for r in subset
            )

    summary_rows = []
    for (depth, nodes, internal, budget, cap, method), subset in sorted(grouped.items()):
        ms = [float(r["seconds"]) * 1000.0 for r in subset]
        med, q1, q3, iqr = quantiles_iqr(ms)
        exact_ms = exact_medians.get((depth, budget), med)
        summary_rows.append(
            {
                "depth": depth,
                "nodes": nodes,
                "internal_nodes": internal,
                "budget": budget,
                "split_cap": cap,
                "method": method,
                "rounds": len(subset),
                "median_ms": med,
                "q1_ms": q1,
                "q3_ms": q3,
                "iqr_ms": iqr,
                "speedup_vs_exact": exact_ms / med if med > 0.0 else 0.0,
                "dp_transitions": int(subset[0]["dp_transitions"]),
                "hull_merges": int(subset[0]["hull_merges"]),
            }
        )

    write_csv(out_dir / "timing_summary.csv", summary_rows)
    return summary_rows


def write_checksums(out_dir: Path) -> None:
    files = sorted(p for p in out_dir.iterdir() if p.is_file() and p.name != "SHA256SUMS.json")
    manifest = {p.name: sha(p) for p in files}
    (out_dir / "SHA256SUMS.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )


def main() -> None:
    parser = argparse.ArgumentParser(__doc__)
    parser.add_argument(
        "--out",
        type=Path,
        default=ROOT / "docs/allocation-bounds",
        help="Destination directory for compact CSV summaries",
    )
    parser.add_argument(
        "--v1-zip",
        type=Path,
        default=ROOT / "docs/allocation-v1/evidence.zip",
        help="Frozen allocation-v1 evidence ZIP (read-only)",
    )
    parser.add_argument("--exe", type=Path, help="Path to sdf_allocation_bounds_bench")
    parser.add_argument("--stress-csv", type=Path, help="Path to stress_cases.csv")
    parser.add_argument("--timing-csv", type=Path, help="Path to timing_raw.csv")
    parser.add_argument("--skip-v1", action="store_true", help="Skip allocation-v1 audit")
    args = parser.parse_args()

    report: dict[str, object] = {}
    if not args.skip_v1:
        report["v1_audit"] = audit_allocation_v1(args.v1_zip, args.out, args.exe)
    if args.stress_csv:
        report["stress"] = summarize_stress(args.stress_csv, args.out)
    if args.timing_csv:
        report["timing_rows"] = len(summarize_timing(args.timing_csv, args.out))
    write_checksums(args.out)
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
