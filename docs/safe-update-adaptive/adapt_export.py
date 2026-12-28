"""Flatten one JSON per process, retaining timeouts and unsuccessful trials."""

import csv
from pathlib import Path
import json
import sys

keys = (
    "run ds size rank q valid split kind binary mode t rep node limit cap status input edges applied changed pos neg final "
    "ms init search write span_ms pipeline tail begin_ms end_ms wall algorithm alternate active min_jobs max_jobs jobs "
    "head_loads head_slots partitions advances splits shared stolen nested nested_candidates relayed max_level "
    "remote_candidates remote_borrows domains replica_bytes remote_loads writers trained paired_samples fallbacks exe"
).split()
out = csv.DictWriter(sys.stdout, keys, extrasaction="ignore", lineterminator="\n")
out.writeheader()
catalog = {(x["ds"], x["size"], x["rank"]): x for x in csv.DictReader(open("catalog.csv"))}
for run in sys.argv[1:]:
    folder = Path("exp") / run
    records = sorted(folder.glob("*.json"))
    assert records, folder
    for path in records:
        x = json.loads(path.read_text())
        c = catalog[x["ds"], x["size"], x["rank"]]
        assert x["sha256"] == c["sha256"] and x["path"] == c["path"]
        if x["status"] not in ("ok", "timeout"):
            print(run, path.name, x["status"], x.get("error", "")[-100:], file=sys.stderr)
        out.writerow(dict(x, run=run))
