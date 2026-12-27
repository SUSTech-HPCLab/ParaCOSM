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
assert len(controls) == 16
for r in controls:
    r["tail_gain"] = float(r["oldtail_search"]) / float(r["new_search"])
    r["copy_gain"] = float(r["nocopy_search"]) / float(r["new_search"])
for key, value in [
    ("RESULTS", rows),
    ("REPEATS", read("repeat_medians")),
    ("READING", read("routing_medians")),
    ("PAIRS", read("paired_medians")),
    ("CONTROLS", controls),
    ("SAMPLES", read("tails")),
    ("INDEX", read("replicas")),
    ("TOUCH", read("placement")),
]:
    assert html.count("/*" + key + "*/") == 1, key
    html = html.replace("/*" + key + "*/", json.dumps(value, ensure_ascii=False))
Path("Amazon.html").write_text(html.replace("/*SHAPES*/", topology))
