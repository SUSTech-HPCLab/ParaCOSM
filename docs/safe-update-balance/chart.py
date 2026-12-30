"""Generate a self-contained SVG directly from the four-way comparison."""

import csv
from pathlib import Path
import sys
from xml.sax.saxutils import escape


def shade(x):
    if x is None:
        return "#eff3f6", "#486072"
    if x < 0.95:
        return "#ffd3b3", "#7d310f"
    if x < 1:
        return "#ffecda", "#873d14"
    if x < 1.10:
        return "#edf4f7", "#1b384a"
    if x < 1.35:
        return "#cceedf", "#0c4e42"
    if x < 1.65:
        return "#7dd7bb", "#0a392f"
    if x < 1.90:
        return "#16796a", "#ffffff"
    return "#084d46", "#ffffff"


def chart(root):
    with (root / "summary.csv").open() as f:
        by_key = {
            (r["ds"], r["algorithm"], int(r["size"])): r
            for r in csv.DictReader(f)
            if r["scope"] == "evaluation"
        }
    lines = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 1200 714" width="1200" height="714" role="img">',
        "<title>Safe Update speedups by query size on active evaluation files</title>",
        '<rect width="1200" height="714" fill="white"/>',
        '<g font-family="DejaVu Sans, Arial, sans-serif" fill="#142f45">',
    ]

    def label(x, y, s, size=17, weight=400, align="start", color="#142f45"):
        lines.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{weight}" '
            f'text-anchor="{align}" fill="{color}">{escape(s)}</text>'
        )

    label(30, 42, "Safe Update   /   16 and 32 threads", 29, 700)
    label(
        30,
        74,
        "Elapsed-time ratios for the same completed inputs. Larger is faster. Orange marks a slowdown.",
        18,
    )
    panels = [
        (195, "auto_scale", "Thread scaling", "Auto 16T / Auto 32T"),
        (692, "speed32", "Change at 32 threads", "Previous 32T / Auto 32T"),
    ]
    for x, _, title, subtitle in panels:
        label(x, 121, title, 22, 700)
        label(x, 147, subtitle, 17, 400, color="#466178")
        for i, k in enumerate(range(6, 11)):
            label(x + 47 + 96 * i, 181, str(k) + "v", 17, 700, "middle")
    for j, (code, ds) in enumerate(
        [("AZ", "Amazon"), ("LJ", "LiveJournal"), ("LS", "LSBench"), ("OK", "Orkut-R")]
    ):
        y = 192 + j * 115
        label(30, y + 30, ds, 18, 700)
        for t, algo in enumerate(["tf", "sb"]):
            top = y + t * 52
            label(157, top + 30, algo.upper(), 16, 700, "middle")
            for x, field, _, _ in panels:
                for i, size in enumerate(range(6, 11)):
                    r = by_key[code, algo, size]
                    value = float(r[field]) if r[field] else None
                    fill, ink = shade(value)
                    left = x + 96 * i
                    lines.append(
                        f'<rect x="{left}" y="{top}" width="93" height="49" rx="4" fill="{fill}"/>'
                    )
                    label(
                        left + 47,
                        top + 22,
                        f"{value:.2f}×" if value is not None else "—",
                        18,
                        700,
                        "middle",
                        ink,
                    )
                    label(left + 47, top + 40, r["paired4"] + " / " + r["n"], 13, 400, "middle", ink)
    label(
        30,
        669,
        "TF = TurboFlux     SB = SymBi     6v–10v = query vertices     Auto = runtime selection",
        16,
    )
    label(
        30,
        695,
        "Small numbers show four-way completions / active simple queries at ranks 10–99. Timeout limit 6 s.",
        16,
    )
    lines.append("</g></svg>")
    (root / "speedups.svg").write_text("\n".join(lines) + "\n")


if __name__ == "__main__":
    chart(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent)
