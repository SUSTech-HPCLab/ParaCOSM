import csv
import re
import statistics
from pathlib import Path


def read(name):
    return list(csv.DictReader(open(name + ".csv")))


def write(name, rows):
    with open(name + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


a = read("comparison")
assert len(a) == 129 and len(read("trials")) == 774
for group in ("", "previous/"):
    trials = read(group + "trials")
    assert len(trials) == 774
    assert len({(r["path"], r["threads"], r["trial"]) for r in trials}) == 774
    idx = {(r["path"], r["threads"], r["trial"]): r for r in trials}
    for r in a:
        for t in ("16", "32"):
            samples = [idx[r["path"], t, str(i)] for i in range(1, 4)]
            for s in samples:
                assert s["node"] == r["node"]
                for key in ["positive", "negative", "applied", "unsafe"]:
                    assert r[key] == s[key]
                if not group:
                    stem = "runs/new-" + r["id"] + "-" + t + "-" + s["trial"]
                    log = Path(stem + ".log").read_text()
                    assert s["ok"] == "True" and s["rc"] == "0"
                    assert re.search(r"Incremental Matching: ([\d.]+)", log)
                    assert float(re.search(r"Incremental Matching: ([\d.]+)", log)[1]) == float(s["ms"])
                    for key in (
                        "init",
                        "search",
                        "write",
                        "tail",
                        "pipeline",
                        "writers",
                        "active",
                        "jobs",
                        "span_ms",
                        "begin_ms",
                        "end_ms",
                        "head_loads",
                        "advances",
                        "splits",
                        "shared",
                        "stolen",
                        "nested",
                        "nested_candidates",
                        "relayed",
                        "max_level",
                        "domains",
                        "remote_loads",
                        "remote_candidates",
                        "remote_borrows",
                    ):
                        assert float(re.search(r"\b" + key + r"=([\d.e+-]+)", log)[1]) == float(s[key])
            for field in (
                ["ms", "init", "search", "write", "wall_s", "pipeline", "advances", "head_loads"]
                + ["span_ms", "overlap"]
                + (
                    []
                    if group
                    else [
                        "writers",
                        "splits",
                        "shared",
                        "stolen",
                        "nested",
                        "nested_candidates",
                        "relayed",
                        "max_level",
                        "domains",
                        "remote_loads",
                        "remote_candidates",
                        "remote_borrows",
                    ]
                )
            ):
                median = statistics.median(float(s[field]) for s in samples)
                assert abs(float(r[("old_" if group else "") + field + t]) - median) < 1e-5
print("PASS all 774 new and 774 baseline trials, 129 matched queries")
assert len(read("distinct100")) == len(read("complete_unique100")) == len(read("complete8v")) == 100
for f in ["distinct100", "complete_unique100"]:
    assert len({r["representative"] for r in read(f)}) == 100
for field in ("init", "search", "ms"):
    for t in ("16", "32"):
        assert all(float(r[field + t]) > 0 for r in a)
fixed = {r["path"] for r in read("previous/distinct100") if r["short28"] == "1"}
assert len(fixed) == 28 and fixed == {r["path"] for r in read("distinct100") if r["short28"] == "1"}
print("PASS fixed memberships and stage timing")
