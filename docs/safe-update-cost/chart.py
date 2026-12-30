"""Render the main evaluation from the audited summaries (matplotlib)."""

import csv
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch


NAMES = {"AZ": "Amazon", "LJ": "LiveJournal", "LS": "LSBench", "OK": "Orkut-R"}
INK, MUTED, PAPER = "#152f43", "#49677b", "#f5f8fa"


def load(path):
    with path.open() as src:
        return {(r["ds"], r["algorithm"], r["size"], r.get("threads")): r
                for r in csv.DictReader(src) if r["subset"] == "evaluation"}


def shade(v):
    for cut, bg, fg in [
        (0.90, "#f6ac7c", "#66270d"), (0.98, "#ffe4cd", "#86390d"),
        (1.02, "#eaf0f4", INK), (1.15, "#cdf1e4", "#075447"),
        (1.4, "#80d8bf", "#083a32"), (1.7, "#147869", "white"),
    ]:
        if v < cut:
            return bg, fg
    return "#045349", "white"


def render(root):
    summary, coverage = load(root / "summary.csv"), load(root / "coverage.csv")
    fig = plt.figure(figsize=(15.2, 8.4), facecolor="white")
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1520), ylim=(840, 0))
    ax.axis("off")

    def label(x, y, s, size=11, color=INK, bold=False, align="left"):
        ax.text(x, y, s, fontsize=size, color=color, ha=align, va="center",
                weight="bold" if bold else "normal")

    def tile(x, y, w, v):
        bg, fg = shade(float(v)) if v else (PAPER, MUTED)
        ax.add_patch(FancyBboxPatch((x-w/2, y-21), w, 42, boxstyle="round,pad=0,rounding_size=5",
                                    linewidth=0, facecolor=bg))
        label(x, y, f"{float(v):.2f}×" if v else "–", 11, fg, True, "center")

    label(46, 42, "Safe Update    /    Runtime cost model", 21, bold=True)
    label(46, 83, "Active simple queries   ·   Evaluation ranks 10–99   ·   Complete insertion streams   ·   6 s incremental limit", 12, MUTED)
    for x, w, name in [(46, 273, "Workload"), (338, 276, "Completed at 32 threads"),
                       (636, 545, "32-thread speedup by query size"), (1204, 271, "16 → 32 scaling")]:
        label(x, 146, name, 12, bold=True)
        ax.plot([x, x+w], [169, 169], color="#a7bdc8", lw=1)
    for x, s in [(46, "Graph"), (205, "Engine"), (338, "auto"), (467, "cost"),
                 (1204, "auto"), (1336, "cost")]:
        label(x, 194, s, 11, MUTED)
    for j, s in enumerate(["6v", "7v", "8v", "9v", "10v", "All"]):
        label(678+92*j, 194, s, 11, MUTED, j == 5, "center")
    for i, (ds, name) in enumerate(NAMES.items()):
        y = 240 + i * 122
        label(46, y + 26, name, 12, bold=True)
        for j, (a, title) in enumerate([("tf", "TurboFlux"), ("sb", "SymBi")]):
            row = y + j * 51
            label(205, row, title)
            c = coverage[ds, a, "all", "32"]
            for x, v in [(338, "auto"), (467, "cost")]:
                label(x, row, f"{c[v+'_ok']} / {c['files']}", 12, INK, v == "cost")
            for k, size in enumerate(["6", "7", "8", "9", "10", "all"]):
                v = summary.get((ds, a, size, None), {}).get("speed32")
                tile(678+92*k, row, 84, v)
            r = summary[ds, a, "all", None]
            tile(1266, row, 124, r["auto_scale"])
            tile(1406, row, 138, r["cost_scale"])
    ax.plot([46, 1475], [706, 706], color="#a7bdc8", lw=1)
    label(46, 740, "Speedup = auto / cost.   Scaling = 16-thread time / 32-thread time.   Higher is better for both ratios.", 12, INK, True)
    label(46, 776, "Ratios use summed incremental times on files completed by both versions at both thread counts per engine.", 11, MUTED)
    label(46, 806, "Completion counts include all eligible files in the evaluation subset. A dash indicates no four-way comparison.", 11, MUTED)
    fig.savefig(root / "scaling.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    render(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
