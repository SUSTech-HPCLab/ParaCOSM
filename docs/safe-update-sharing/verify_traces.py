import csv
import hashlib
from pathlib import Path

from all_traces import patterns

rows = list(csv.DictReader(open("previous/distinct100.csv")))
assert len(rows) == 100
records = []
for r in rows:
    name = r["path"][3:].replace("/", "-")
    base = Path("all_checks") / (name + "-old-32.trace")
    data = base.read_bytes()
    expected = hashlib.sha256(data).hexdigest()
    n = int(r["applied"])
    assert data.count(b"\n") == n and data.splitlines()[-1].split()[1:] == [r["positive"].encode(), b"0"]
    row = dict(path=r["path"], applied=n, positive=r["positive"])
    for exe, t in patterns:
        stem = Path("all_checks") / (name + "-" + exe + "-" + str(t))
        log = stem.with_suffix(".log").read_text()
        h = stem.with_suffix(".sha256").read_text().strip()
        assert h == expected
        assert f"Verified graph edges={2199067 + n}" in log and f"applied={n} " in log
        assert r["positive"] + " positive matches." in log.splitlines()
        row[exe + str(t)] = h
    records.append(row)
assert len(Path("traces.log").read_text().splitlines()) == 100
with open("trace_hashes.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=records[0])
    w.writeheader()
    w.writerows(records)
print(
    "PASS 100 fixed queries, 300 verified graphs and",
    sum(x["applied"] for x in records),
    "reference rows",
)
