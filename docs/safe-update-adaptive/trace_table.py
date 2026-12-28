"""Collect trace comparisons, retaining incomplete attempts."""

import csv
from collections import Counter
from pathlib import Path
from adapt_stats import catalog

expected = {k + (n,) for k, v in catalog.items() if v["valid"] == "ok" and k[2] < 3 for n in [0, 4096]}
with open("trace_verified.csv", "w") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        "ds size rank q prefix baseline new outcome old_status old_count old_pos old_sha256 new_status new_count new_pos new_sha256".split()
    )
    for p in sorted(Path("exp/traces-switchf").glob("*.csv")):
        with p.open() as src:
            row = next(csv.reader(src))
        expected.remove((row[0], int(row[1]), int(row[2]), int(row[4])))
        assert row[5:7] == ["goldf", "switchf"]
        assert (
            row[7] in ("equal", "incomplete")
            and row[8] in ("ok", "timeout")
            and row[12] in ("ok", "timeout")
        ), row
        if row[7] == "equal":
            assert row[8:12] == row[12:16]
        w.writerow(row)
assert not expected
with open("trace_verified.csv") as f:
    print(Counter((r["prefix"], r["outcome"]) for r in csv.DictReader(f)))
