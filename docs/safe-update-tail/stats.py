import csv
import json
import re
import statistics
import sys
from collections import defaultdict
from pathlib import Path

med = statistics.median
geo = statistics.geometric_mean


def write_table(name, rows):
    with open(name + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


catalog = {int(r["id"]): r for r in csv.DictReader(open("catalog.csv"))}
assert len(catalog) == 129
inputs = {
    p: h
    for manifest in ("inputs", "additional", "reserve")
    for h, p in (line.split() for line in Path(manifest + ".sha256").read_text().splitlines())
}
assert all(r["sha256"] == inputs[r["path"]] for r in catalog.values())
records = defaultdict(list)
fail = []
attrs = [
    "init",
    "search",
    "write",
    "tail",
    "pipeline",
    "ms",
    "head_loads",
    "advances",
    "min_jobs",
    "max_jobs",
    "wall_s",
    "rss_mib",
    "span_ms",
    "begin_ms",
    "end_ms",
    "writers",
    "overlap",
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
checkfields = ["positive", "negative", "unsafe", "applied", "algo"]
refs = {}
trials = []


def parse(p):
    a = json.loads(p.read_text())
    q, t, r = a["q"], a["threads"], a["trial"]
    assert a["path"] == catalog[q]["path"] and a["node"] == int(catalog[q]["node"]) and a["exe"] == "new"
    assert t in [16, 32] and r in [1, 2, 3]
    if not a["ok"]:
        assert a["rc"] in (124, 77), (p, a)
        fail.append(
            dict(
                id=q, threads=t, trial=r, rc=a["rc"], reason="timeout" if a["rc"] == 124 else "deferred"
            )
        )
        return
    raw = p.with_suffix(".log").read_text()
    assert re.search(r"^244341 edge updates\.$", raw, re.M)
    assert int(re.search(r"^([0-9]+) positive matches", raw, re.M)[1]) == a["positive"]
    assert a["negative"] == 0 and "0 negative matches." in raw.splitlines()
    assert a["jobs"] == a["applied"] and a["min_jobs"] > 0 and a["active"] == t
    assert 0 < a["writers"] <= t
    assert 0 < a["begin_ms"] < a["end_ms"] <= a["pipeline"]
    assert abs(a["span_ms"] - (a["end_ms"] - a["begin_ms"])) < 0.00001
    a["overlap"] = max(0.0, min(a["search"], a["end_ms"]) - a["begin_ms"])
    assert a["overlap"] <= a["span_ms"] + 0.00001
    assert abs(a["pipeline"] - a["search"] - a["write"]) <= 0.00002 * a["pipeline"] + 0.0005
    assert a["ms"] >= a["init"] + a["pipeline"] + a["tail"] - 0.02
    x, y = map(float, p.with_suffix(".wall").read_text().split())
    a["replica_bytes"] = int(re.search(r"replica_bytes=([0-9]+)", raw)[1])
    assert a["replica_bytes"] in ((0, 3227152) if t == 32 else (0, 1613576))
    a.update(wall_s=x, rss_mib=y / 1024)
    k = catalog[q]["sha256"]
    value = tuple(a[f] for f in checkfields)
    assert refs.setdefault(k, value) == value, (p, refs[k], value)
    records[q, t].append(a)
    trials.append(a)


for p in sorted(Path("runs").glob("new-*-*-[123].json")):
    parse(p)
trials.sort(key=lambda a: (a["q"], a["threads"], a["trial"]))
write_table("trials", trials)
if fail:
    write_table("exceptions", fail)


def merged(q):
    x = dict(catalog[q])
    fields = ["positive", "negative", "unsafe", "applied", "algo"]
    found = records[q, 16] + records[q, 32]
    x.update({k: found[0][k] if found else None for k in fields})
    for t in (16, 32):
        vals = records[q, t]
        x["runs" + str(t)] = len(vals)
        for k in attrs:
            x[k + str(t)] = round(med(v[k] for v in vals), 6) if vals else None
        x["ms_min" + str(t)] = min((v["ms"] for v in vals), default=None)
        x["ms_max" + str(t)] = max((v["ms"] for v in vals), default=None)
    x["paired"] = x["runs16"] == x["runs32"] == 3
    x["speedup"] = round(x["ms16"] / x["ms32"], 7) if x["paired"] else None
    x["wins"] = (
        sum(a["ms"] > b["ms"] for a, b in zip(records[q, 16], records[q, 32])) if x["paired"] else None
    )
    x["timeouts"] = sum(z["id"] == q and z["rc"] == 124 for z in fail)
    return x


rows = [merged(i) for i in range(1, len(catalog) + 1)]
main = rows[:100]
unique = [r for r in main if r["id"] == r["representative"]]
distinct = [r for r in unique if r["id"] != "52"] + rows[100:]
assert len(unique) == 72 and len(distinct) == 100 and len({r["sha256"] for r in distinct}) == 100
write_table("amazon8v", main)
write_table("distinct100", distinct)
allgroups = {"8v": main, "8v-unique": unique, "mixed100": distinct}
for k in ["tree", "cycle", "unicyclic", "multi"]:
    allgroups[k] = [r for r in main if r["shape"] == k]
groups = []
for g, items in allgroups.items():
    a = [r for r in items if r["paired"]]
    if not a:
        continue
    s = [r["speedup"] for r in a]
    v16 = sum(r["ms16"] for r in a)
    v32 = sum(r["ms32"] for r in a)
    gstats = dict(
        group=g,
        N=len(items),
        paired=len(a),
        geo=geo(s),
        median=med(s),
        minimum=min(s),
        maximum=max(s),
        n_faster=sum(v > 1 for v in s),
        over5pct=sum(v >= 1.05 for v in s),
        at_least_1p5=sum(v >= 1.5 for v in s),
        n_pairs_won=sum(r["wins"] for r in a),
        all_3=sum(r["wins"] == 3 for r in a),
        sum16_s=v16 / 1000,
        sum32_s=v32 / 1000,
        sum_speedup=v16 / v32,
    )
    for t in (16, 32):
        for k in ["ms", "search", "write", "init", "wall_s", "rss_mib"]:
            gstats[k + str(t)] = med(r[k + str(t)] for r in a)
    groups.append(gstats)
if groups:
    write_table("groups", groups)
print(len(trials), "good", len(fail), "exceptions")
for g in groups:
    print(g["group"], g["paired"], g["n_faster"], round(g["geo"], 3), g["n_pairs_won"], g["all_3"])
print(
    "weakest",
    [
        (r["id"], round(r["speedup"], 4))
        for r in sorted((r for r in main if r["paired"]), key=lambda r: r["speedup"])[:10]
    ],
)
if "--final" in sys.argv:
    assert all(r["paired"] for r in rows)
    assert not fail
