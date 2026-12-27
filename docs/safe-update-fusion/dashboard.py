import json
from pathlib import Path

from summarize import read

rows = read("comparison")
assert len(rows) == 129
html = Path("template.html").read_text()
topology = Path("topology.json").read_text()
for r in rows:
    g = json.loads(topology)[r["id"]]
    assert len(g["pos"]) == int(r["vertices"]) and len(g["edges"]) == int(r["edges"])
controls = read("control_medians")
assert len(controls) == 24
for key, value in [
    ("RESULTS", rows),
    ("BASE", read("baseline_medians")),
    ("SAMPLES", read("tails")),
    ("CONTROLS", controls),
]:
    assert html.count("/*" + key + "*/") == 1
    html = html.replace("/*" + key + "*/", json.dumps(value, ensure_ascii=False))
Path("Amazon.html").write_text(html.replace("/*SHAPES*/", topology))
