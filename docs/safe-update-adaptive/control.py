"""Pick input subsets explicitly from ranks or the previous study's flags."""

import csv
from pathlib import Path
import os


def select(rows):
    def key(r):
        return r["ds"], r["size"], r["rank"]

    group = os.environ["SELECT"]
    if group == "active":
        with open("eligibility.csv") as f:
            ids = {key(r) for r in csv.DictReader(f) if int(r["expected_applied"])}
    elif group == "previous":
        with open("regressions.csv") as f:
            ids = {key(r) for r in csv.DictReader(f)}
    elif group == "adverse":
        with open("adaptive_flags.csv") as f:
            ids = {key(r) for r in csv.DictReader(f)}
    else:
        raise ValueError(group)
    return [r for r in rows if key(r) in ids]


s = Path("screen.py").read_text()
assert s.count("cpusets=list(") == 1
s = s.replace("cpusets=list(", "rows=select(rows)\ncpusets=list(")
exec(compile(s, "screen.py", "exec"))
