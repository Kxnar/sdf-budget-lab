"""Rebuild the tables in docs/brick.md from the recorded brick study rows."""

import argparse
import csv
import sys
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
from script_paths import ROOT
from verification import require

EVIDENCE = ROOT / "docs" / "brick"
REPORT = ROOT / "docs" / "brick.md"
START, END = "<!-- brick results -->\n", "<!-- end results -->\n"
CAPS = (4, 8, 16, 32, 64, 128)
RIVALS = ("grid_q8", "gauss_q8")
CONTROLS = ("fitted_grid_q8", "fitted_grid_best_bits", "gauss_q8_same_pool")
LABELS = {
    "brick": "Bricks",
    "grid_q8": "Plain q8 grid",
    "gauss_q8": "Gauss q8",
    "fitted_grid_q8": "Fitted q8 grid",
    "fitted_grid_best_bits": "Fitted grid, best bits",
    "gauss_q8_same_pool": "Gauss q8, same fit points",
}
MEASURES = {"volume_mean": "volume", "near_mean": "near"}


def read(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def load(folder):
    cells = {}
    for row in read(folder / "cells.csv"):
        key = row["shape"], int(row["kib"]), row["method"]
        require(key not in cells, f"Duplicate row {key}")
        require(int(row["bytes"]) <= 1024 * key[1], f"Cap exceeded by {key}")
        cells[key] = {
            k: v if k in ("shape", "method", "layout") else float(v or "nan")
            for k, v in row.items()
        }
    controls = read(folder / "controls.csv")
    shapes = [row["shape"] for row in controls]
    expected = {(s, k, m) for s in shapes for k in CAPS for m in LABELS}
    require(cells.keys() == expected, "Missing or unexpected rows")
    return cells, controls, shapes, read(folder / "timing.csv")


def record(cells, pairs, rival, measure, method="brick"):
    """Wins, ties and losses of the method, and the paired ratios."""
    score, ratios = [0, 0, 0], []
    for shape, cap in pairs:
        ours, theirs = (cells[shape, cap, m][measure] for m in (method, rival))
        score[1 if ours == theirs else 0 if ours < theirs else 2] += 1
        ratios.append(ours / theirs if theirs else float("nan"))
    return "/".join(map(str, score)), ratios


def total(cells, pairs, method, measure):
    return int(sum(cells[s, k, method][measure] for s, k in pairs))


def kept(cells, pairs, method):
    found, count = (total(cells, pairs, method, m) for m in ("kept", "centres"))
    return f"{found / count:.2%}" if count else "—"


def targets(cells, pairs):
    """Score the five targets of docs/brick-plan.md against each opponent."""
    rows = []
    small = [(s, k) for s, k in pairs if k <= 8]
    for name, measure, limit in (("volume", "volume_mean", 0.85), ("near", "near_mean", 0.60)):
        row = [f"Lower {name} error in ≥90%, median ratio ≤{limit:.2f}"]
        for rival in RIVALS:
            score, ratios = record(cells, pairs, rival, measure)
            wins = int(score.split("/")[0])
            hit = wins >= 0.9 * len(pairs) and median(ratios) <= limit
            row.append(f"{wins}/{len(pairs)}, {median(ratios):.2f} · {'hit' if hit else 'miss'}")
        rows.append(row)
    row = ["No fewer points inside thin parts kept, in total and at 4–8 KiB"]
    for rival in RIVALS:
        hit = all(
            total(cells, group, "brick", "kept") >= total(cells, group, rival, "kept")
            for group in (pairs, small)
        )
        shares = [
            f"{kept(cells, group, 'brick')} vs {kept(cells, group, rival)}"
            for group in (pairs, small)
        ]
        row.append(f"{'; '.join(shares)} · {'hit' if hit else 'miss'}")
    rows.append(row)
    for label, measures in (
        ("No more wrong rays", ("missed", "false")),
        ("No more bad meshes", ("mesh_failed",)),
    ):
        row = [label]
        for rival in RIVALS:
            ours, theirs = (
                sum(total(cells, pairs, m, measure) for measure in measures)
                for m in ("brick", rival)
            )
            row.append(f"{ours:,} vs {theirs:,} · {'hit' if ours <= theirs else 'miss'}")
        rows.append(row)
    return rows


def lines(cells, controls, shapes, timing):
    pairs = [(s, k) for s in shapes for k in CAPS]
    thin = [row["shape"] for row in controls if int(row["centres"])]
    thick = [s for s in shapes if s not in thin]
    out = ["## Results\n"]
    out.append(
        f"All {len(shapes)} shapes at all {len(CAPS)} budgets, {len(pairs)} cases. Errors are means"
        " over cases with equal weight. Rays count wrong answers out of"
        f" {sum(int(r['hits']) for r in controls) * len(CAPS):,} true hits and"
        f" {sum(3456 - int(r['hits']) for r in controls) * len(CAPS):,} true misses.\n"
    )
    out.append(
        "| Method | Volume error | Near error | Points inside thin parts kept | Missed rays | False"
        " rays | Bad meshes |"
    )
    out.append("| :-- | --: | --: | --: | --: | --: | --: |")
    for method, label in LABELS.items():
        errors = [mean(cells[s, k, method][m] for s, k in pairs) for m in MEASURES]
        counts = [total(cells, pairs, method, m) for m in ("missed", "false", "mesh_failed")]
        out.append(
            f"| {label} | {errors[0]:.5f} | {errors[1]:.5f} | {kept(cells, pairs, method)} |"
            f" {counts[0]:,} | {counts[1]:,} | {counts[2]}/{len(pairs)} |"
        )
    out.append("\n### Targets\n")
    out.append("| Target | Against plain q8 grid | Against Gauss q8 |")
    out.append("| :-- | --: | --: |")
    out += [f"| {' | '.join(row)} |" for row in targets(cells, pairs)]
    out.append("\n### Case by case\n")
    out.append(
        "Wins/ties/losses for the bricks, then the median paired error ratio and the worst one."
        " Below 1 favours the bricks.\n"
    )
    out.append("| Against | Shapes | Volume | Median | Worst | Near | Median | Worst |")
    out.append("| :-- | :-- | --: | --: | --: | --: | --: | --: |")
    for rival in RIVALS + CONTROLS:
        for name, group in (("thin", thin), ("thick", thick)):
            chosen = [(s, k) for s, k in pairs if s in group]
            if not chosen:
                continue
            row = []
            for measure in MEASURES:
                score, ratios = record(cells, chosen, rival, measure)
                row += [score, f"{median(ratios):.2f}", f"{max(ratios):.2f}"]
            out.append(f"| {LABELS[rival]} | {name} | {' | '.join(row)} |")
    out.append("\nThe same count for surfaces, where ties are common.\n")
    out.append("| Against | Shapes | Missed rays | False rays | Bad meshes |")
    out.append("| :-- | :-- | --: | --: | --: |")
    for rival in RIVALS + CONTROLS[:2]:
        for name, group in (("thin", thin), ("thick", thick)):
            chosen = [(s, k) for s, k in pairs if s in group]
            if chosen:
                scores = [
                    record(cells, chosen, rival, m)[0] for m in ("missed", "false", "mesh_failed")
                ]
                out.append(f"| {LABELS[rival]} | {name} | {' | '.join(scores)} |")
    out.append("\n### By budget\n")
    out.append(
        "| KiB | Method | Volume error | Near error | Points inside thin parts kept | Missed |"
        " False | Bad meshes |"
    )
    out.append("| --: | :-- | --: | --: | --: | --: | --: | --: |")
    for cap in CAPS:
        chosen = [(s, cap) for s in shapes]
        for method in ("brick",) + RIVALS + CONTROLS[:1]:
            errors = [mean(cells[s, k, method][m] for s, k in chosen) for m in MEASURES]
            counts = [total(cells, chosen, method, m) for m in ("missed", "false", "mesh_failed")]
            out.append(
                f"| {cap} | {LABELS[method]} | {errors[0]:.5f} | {errors[1]:.5f} |"
                f" {kept(cells, chosen, method)} | {counts[0]} | {counts[1]} | {counts[2]} |"
            )
    out.append("\n### Every shape and budget\n")
    out.append(
        "Each entry is bricks / plain q8 grid / Gauss q8. Errors are multiplied by 1,000."
        " Wrong rays add misses and false hits.\n"
    )
    out.append(
        "| Shape | KiB | Volume error | Near error | Points inside thin parts kept | Wrong rays |"
        " Bad mesh |"
    )
    out.append("| :-- | --: | --: | --: | --: | --: | --: |")
    for shape, cap in pairs:
        rows = [cells[shape, cap, m] for m in ("brick",) + RIVALS]
        entry = [" / ".join(f"{1000 * r[m]:.2f}" for r in rows) for m in MEASURES]
        entry.append(
            " / ".join(f"{r['kept'] / r['centres']:.1%}" for r in rows) if shape in thin else "—"
        )
        entry.append(" / ".join(str(int(r["missed"] + r["false"])) for r in rows))
        entry.append(" / ".join("yes" if r["mesh_failed"] else "no" for r in rows))
        out.append(f"| {shape} | {cap} | {' | '.join(entry)} |")
    out.append("\n### Decode speed\n")
    out.append(
        "Nanoseconds per scalar query, median over shapes. The ratio is the median over shapes of"
        " the paired median, with its range. Above 1 means the bricks are slower.\n"
    )
    out.append("| KiB | Points | Against | Bricks | Rival | Ratio | Range |")
    out.append("| --: | :-- | :-- | --: | --: | --: | --: |")
    groups = defaultdict(list)
    for row in timing:
        groups[int(row["kib"]), row["points"], row["rival"]].append(row)
    for (cap, points, rival), rows in groups.items():
        require(len(rows) == len(shapes), "Missing timing rows")
        ours, theirs, ratio = (
            [float(r[k]) for r in rows] for k in ("brick_ns", "rival_ns", "ratio")
        )
        out.append(
            f"| {cap} | {points} | {LABELS[rival]} | {median(ours):.0f} | {median(theirs):.0f} |"
            f" {median(ratio):.2f} | {min(ratio):.2f}–{max(ratio):.2f} |"
        )
    return "\n".join(out) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=EVIDENCE)
    parser.add_argument("--print", action="store_true", help="write the tables to stdout only")
    parser.add_argument("--check", action="store_true", help="fail if docs/brick.md is stale")
    args = parser.parse_args()
    tables = lines(*load(args.data))
    if args.print:
        print(tables)
        return
    text = REPORT.read_text(encoding="utf-8")
    head, rest = text.split(START)
    tail = rest.split(END)[1]
    updated = head + START + tables + END + tail
    if args.check:
        require(updated == text, "docs/brick.md does not match its rows")
    else:
        REPORT.write_text(updated, encoding="utf-8")


if __name__ == "__main__":
    main()
