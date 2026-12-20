"""Plot equal-case results from the verified sampling study."""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from pareto_study import manifest
from tail_evidence import rows


def plot(folder, output):
    manifest(folder)
    table = [r for r in rows(folder / "summary.csv") if r["n"] == r["mc_n"]]
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2), layout="constrained")
    styles = [
        ("mc", "Ordinary MC", "#263755", "o"),
        ("grid", "Jittered grid", "#008575", "s"),
        ("antithetic", "Antithetic", "#ba501a", "^"),
    ]
    for ax, metric, title, scale in zip(
        axes,
        ["variance", "regret"],
        ["Variance of estimated MAE  (×10⁻⁹)", "Mean selection regret  (×10⁻⁶)"],
        [1e9, 1e6],
        strict=True,
    ):
        for method, label, color, marker in styles:
            group = [r for r in table if r["method"] == method]
            budgets = [int(r["n"]) for r in group]
            ax.plot(
                budgets,
                [float(r[metric]) * scale for r in group],
                marker=marker,
                label=label,
                color=color,
                lw=2,
            )
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_title(title, loc="left", pad=12, fontsize=12)
        ax.set_xscale("log")
        ax.set_xticks(budgets, labels=budgets)
        ax.minorticks_off()
        ax.set_xlabel("Validation labels", labelpad=8)
        ax.grid(axis="y", alpha=0.25)
        ax.set_ylim(bottom=0)
    axes[0].legend(frameon=False)
    fig.savefig(output, dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verified", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    plot(args.verified, args.output)
