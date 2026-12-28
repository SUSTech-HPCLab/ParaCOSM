"""Draw a fixed-cohort view of 32-thread gains and 16-to-32 scaling."""

import csv
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
from html import escape
from math import log2

root = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent
with (root / "phases.csv").open() as src:
    rows = {(r["ds"], r["size"], r["metric"]): r for r in csv.DictReader(src)}
svg = [
    """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1160 1012" width="1160" height="1012" role="img" aria-labelledby="t d">
<title id="t">Matched Safe Update performance</title>
<desc id="d">Mean search and incremental wall-time ratios at 32 threads, and change in scaling from 16 to 32 threads. Positive ratios above 1 show gains. The same active files completed by all four configurations are used in each row.</desc>
<style>text{font-family:Inter,-apple-system,BlinkMacSystemFont,Arial,sans-serif;font-variant-numeric:tabular-nums}</style>"""
]
ink = "#132f43"
gray = "#526979"
teal = "#007669"
orange = "#ab461d"


def rect(x, y, w, h, color, r=0):
    svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{color}" rx="{r}"/>')


def txt(x, y, s, size=15, c=ink, wt=450, anchor="start"):
    svg.append(
        f'<text x="{x}" y="{y}" fill="{c}" font-size="{size}" font-weight="{wt}" text-anchor="{anchor}">{escape(str(s))}</text>'
    )


def line(x1, y1, x2, y2, c, width=1):
    svg.append(f'<path d="M{x1} {y1}L{x2} {y2}" stroke="{c}" stroke-width="{width}"/>')


def bar(x, y, v):
    w = min(92, abs(log2(v)) * 54)
    color = teal if v >= 1 else orange
    rect(x - w if v < 1 else x, y - 6, w, 12, color, 2)
    line(x, y - 10, x, y + 10, "#788d91")
    txt(x + 163, y + 5, f"{v:.2f}×", 15, color, 650, "end")


rect(0, 0, 1160, 1012, "#f7f9fa")
txt(32, 36, "SAFE UPDATE     /     MATCHED ACTIVE QUERIES", 14, teal, 720)
txt(32, 75, "32-thread speedups and scaling by query size", 28, ink, 700)
txt(
    32,
    106,
    "Each row uses the same files for both builds at 16 and 32 threads. N counts files with applied updates and four completions.",
    16,
    gray,
)
rect(20, 129, 1120, 60, ink, 8)
for x, label in [
    (36, "Dataset"),
    (203, "Size"),
    (279, "N"),
    (446, "Search"),
    (696, "Incremental"),
    (968, "16 → 32 scaling"),
]:
    txt(x, 154, label, 16, "white", 650, "start" if x == 36 else "middle")
for x, label in [
    (36, "6 s per run"),
    (203, "vertices"),
    (279, "files"),
    (446, "old ÷ new  ·  32T"),
    (696, "old ÷ new  ·  32T"),
    (968, "old      →      new"),
]:
    txt(x, 175, label, 13, "#c2d2db", 400, "start" if x == 36 else "middle")
for i, (ds, label) in enumerate(
    [("AZ", "Amazon"), ("LJ", "LiveJournal"), ("LS", "LSBench"), ("OK", "Orkut-R")]
):
    y = 196 + i * 185
    rect(20, y, 1120, 179, "#ffffff" if i % 2 == 0 else "#eef3f5", 6)
    txt(36, y + 30, label, 18, ink, 680)
    for j, n in enumerate(["6", "7", "8", "9", "10", "all"]):
        cy = y + 16 + j * 29
        if j == 5:
            line(177, cy - 15, 1126, cy - 15, "#c6d3d9")
        r = rows[ds, n, "ms"]
        z = rows[ds, n, "search"]
        assert r["common"] == z["common"]
        txt(203, cy + 5, n, 15, ink, 700 if j == 5 else 450, "middle")
        txt(279, cy + 5, r["common"], 15, gray, 500, "middle")
        bar(395, cy, float(z["speed32"]))
        bar(645, cy, float(r["speed32"]))
        a, b = float(r["old_scale"]), float(r["new_scale"])
        txt(900, cy + 5, f"{a:.2f}×", 15, gray, 450, "middle")
        txt(968, cy + 5, "→", 17, gray, 450, "middle")
        txt(1036, cy + 5, f"{b:.2f}×", 15, teal if b >= a else orange, 680, "middle")
txt(
    32,
    960,
    "Bars use a log scale centered at 1×. Scaling is total time at 16 threads divided by total time at 32 threads.",
    15,
    gray,
)
txt(
    32,
    987,
    "b1da6c8  →  "
    + (root / "engine.txt").read_text().strip()[:7]
    + "      ·      Held-out simple connected files, ranks 10–99      ·      No Version ID",
    14,
    gray,
)
svg.append("</svg>")
ET.fromstring("".join(svg))
(root / "scaling.svg").write_text("\n".join(svg) + "\n")
