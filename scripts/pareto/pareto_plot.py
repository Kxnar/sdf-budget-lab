"""Render all four coordinates of the verified empirical frontier as an offline dot plot."""

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "common"))
import script_paths  # noqa: F401

# isort: split
from pareto_study import POLICIES, frontiers, manifest
from tail_evidence import rows
from verification import require

STYLE = """
:root {
    font-family: system-ui, sans-serif;
    color: var(--foreground, #172a38);
    --ink: var(--chart-1, #007474);
    --line: var(--border, #c8d5da);
}
figure { margin: 0; font-size: 14px; font-variant-numeric: tabular-nums }
.grid { display: grid; grid-template-columns: 1fr repeat(4, 1.2fr); gap: 0 16px }
.grid > * { min-width: 0; padding: 9px 0 }
strong, header { align-self: center }
header { font-weight: 600 }
strong { white-space: nowrap }
.track { background: var(--line); display: block; height: 2px; margin: 7px 5px 0 }
.dot { position: relative; display: block; width: 7px; height: 7px; box-sizing: border-box;
       border-radius: 50%; border: 1.5px solid; transform: translate(-50%, -40%) }
.front .dot { background: var(--ink); border-color: var(--ink) }
strong.front { color: var(--ink) }
figcaption { margin-top: 12px; line-height: 1.45; font-size: 13px }
@media(max-width:520px) {
    .grid { grid-template-columns: 66px repeat(4, 1fr); gap: 0 5px; font-size: 11px }
    figcaption { font-size: 12px }
}
"""


def plot(folder):
    manifest(folder)
    data = rows(folder / "summary.csv")
    require([r["policy"] for r in data] == list(POLICIES), "Unexpected policy set")
    for r in data:
        for key in ("near_mae", "near_cvar99", "probe_miss", "bytes"):
            r[key] = float(r[key])
        r["recall"] = 1 - r["probe_miss"]
    frontiers(data)
    metrics = [
        ("MAE ↓", "near_mae", 1000, ".3f"),
        ("CVaR99 ↓", "near_cvar99", 1000, ".3f"),
        ("Recall ↑", "recall", 100, ".2f"),
        ("Bytes ↓", "bytes", 1, ",.0f"),
    ]
    cells = ["<header>Policy</header>"]
    columns = []
    for title, key, scale, fmt in metrics:
        values = [scale * r[key] for r in data]
        low, high = min(values), max(values)
        cells.append(f"<header>{title}</header>")
        column = []
        for v in values:
            x = 50 if low == high else 100 * (v - low) / (high - low)
            label = format(v, fmt) + ("%" if key == "recall" else "")
            column.append(
                f'{label}<span class="track"><span class="dot" style="left:{x:.3f}%"></span></span>'
            )
        columns.append(column)
    for i, row in enumerate(data):
        status = "front" if row["front"] else "dominated"
        symbol = "●" if row["front"] else "○"
        cells.append(f'<strong class="{status}">{symbol} {row["policy"]}</strong>')
        for column in columns:
            cells.append(f'<div class="{status}">{column[i]}</div>')
    return f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Empirical q8 frontier</title><style>{STYLE}</style></head>
<body><figure><div class="grid">{''.join(cells)}</div>
<figcaption>● Nondominated &nbsp; ○ Dominated &nbsp; · &nbsp; Arrows show preferred direction.
Each track spans its column’s minimum to maximum. Errors are near-surface distances in
thousandths of a scene unit. Recall is the weaker of inside and outside probe recall
per case. All values are equal-case means.</figcaption></figure></body></html>"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("verified", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    html = plot(args.verified)
    with args.out.open("x", encoding="utf-8") as stream:
        stream.write(html)


if __name__ == "__main__":
    main()
