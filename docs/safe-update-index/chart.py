"""Small multiples on an identical six-way denominator, for the GitHub README."""

from pathlib import Path
from xml.sax.saxutils import escape
from report import read


def color(ratio):
    if not ratio:
        return "#f0f3f5", "#6b7884"
    x = float(ratio)
    if x < 1:
        return "#ffd9b7", "#87370a"
    if x < 1.2:
        return "#e6f5ef", "#114c43"
    if x < 1.4:
        return "#bde6da", "#114c43"
    if x < 1.6:
        return "#70c4b4", "#103937"
    if x < 1.8:
        return "#177f76", "#ffffff"
    return "#0d504e", "#ffffff"


def draw(root):
    data = {
        (r["ds"], r["size"], r["algorithm"]): r
        for r in read(root / "common.csv")
        if r["scope"] == "evaluation"
    }
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1050" height="812" viewBox="0 0 1050 812">',
        "<title>16 to 32 thread scaling by query size</title>",
        '<rect width="1050" height="812" fill="white"/>',
        '<g font-family="system-ui, sans-serif" fill="#1b3040">',
    ]

    def label(x, y, content, size=16, bold=400, align="start", fg="#1b3040"):
        svg.append(
            f'<text x="{x}" y="{y}" font-size="{size}" font-weight="{bold}" '
            f'text-anchor="{align}" fill="{fg}">{escape(content)}</text>'
        )

    label(24, 41, "Safe Update   /   16 → 32 threads", 27, 700)
    label(
        24,
        71,
        "Incremental time ratio   ·   above 1× favors 32 threads   ·   orange indicates slowdown",
        16,
    )
    for i, text in enumerate(["6", "7", "8", "9", "10", "All sizes"]):
        label(280 + 134 * i, 110, text, 17, 600, "middle")
    label(24, 110, "Query vertices", 16, 600)
    for g, (ds, name) in enumerate(
        [("AZ", "Amazon"), ("LJ", "LiveJournal"), ("LS", "LSBench"), ("OK", "Orkut-R")]
    ):
        y = 124 + 156 * g
        label(24, y + 19, name, 18, 700)
        for i, size in enumerate(["6", "7", "8", "9", "10", "all"]):
            x = 280 + 134 * i
            ref = data[ds, size, "tf"]
            label(
                x,
                y + 18,
                ref["n"] + " / " + ref["inputs"],
                14,
                500,
                "middle",
                "#576777",
            )
            for k, (alg, title) in enumerate(
                [("tf", "TurboFlux"), ("sb", "SymBi"), ("gf", "GraphFlow")]
            ):
                top = y + 26 + 39 * k
                r = data[ds, size, alg]
                assert r["n"] == ref["n"]
                if not i:
                    label(24, top + 24, title, 16, 500)
                bg, fg = color(r["speed"])
                svg.append(
                    f'<rect x="{x - 64}" y="{top}" width="128" height="35" rx="5" fill="{bg}"/>'
                )
                ratio = f"{float(r['speed']):.2f}×" if r["speed"] else "—"
                label(x, top + 24, ratio, 17, 700 if i == 5 else 500, "middle", fg)
    label(
        24,
        766,
        "Counts show six-way completions / eligible files. All sizes divides the two time totals.",
        15,
    )
    label(
        24,
        791,
        "Ranks 10–99, simple connected queries with relevant insertions. 6-second matching limit per run.",
        15,
    )
    svg.append("</g></svg>")
    (root / "scaling.svg").write_text("\n".join(svg) + "\n")


if __name__ == "__main__":
    draw(Path(__file__).resolve().parent)
