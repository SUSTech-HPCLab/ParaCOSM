"""Retest partially timed-out LiveJournal groups with a separate 30-second budget."""

from collections import Counter, defaultdict
import argparse
import concurrent.futures
import itertools
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from results import ENGINES, FIELDS, TEAMS, active, catalog, key, ok, ratio, read, report, write
import matrix

VERSIONS = ("byte", "auto")
FIELDS_TO_MATCH = ("pos", "neg", "changed", "wraps", "at_cap")


def cases(folder):
    groups = defaultdict(dict)
    for name in ("trials", "rings"):
        for r in read(folder / (name + ".csv")):
            if r["valid"] == "ok" and r["ds"] == "LJ" and active[key(r)]:
                groups[key(r)][name, r.get("variant", r["layout"]), r["algorithm"], r["threads"]] = r
    picked = {}
    for k, g in sorted(groups.items()):
        for a in ENGINES:
            main = [g["trials", v, a, t] for v, t in itertools.product(VERSIONS, TEAMS)]
            rings = [
                r
                for (source, v, engine, t), r in g.items()
                if source == "rings" and engine == a and v != "first"
            ]
            if any(map(ok, main + rings)) and not all(map(ok, main + rings)):
                loss = ok(main[1]) and not ok(main[3])
                picked[k, a] = (loss, next(r for r in main + rings if ok(r)))
    return picked


def run(args, picked):
    layouts, versions = {}, {}
    for v, exe in zip(VERSIONS, (args.before, args.cycle)):
        folder = args.runs / v
        folder.mkdir(parents=True, exist_ok=True)
        layouts[folder] = v
        versions[v] = folder, exe, matrix.digest(exe)
    matrix.opts = SimpleNamespace(
        data=args.data, resident=False, mode="safe_parallel", limit=0, seconds=30, layouts=layouts
    )
    items = sorted(picked, key=lambda item: not picked[item][0])

    def lane(i):
        for j, (k, a) in enumerate(items[i::4]):
            loss, _ = picked[k, a]
            for t in TEAMS[:: (-1) ** ((i + j) % 2)]:
                for rep in range(3 if loss and t == "32" else 1):
                    for v in VERSIONS[:: (-1) ** ((i + j + rep + (t == "32")) % 2)]:
                        matrix.run(2 * i, catalog[k], a, int(t), rep, {}, versions[v])
            print("boundary", i, k, a, flush=True)

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    raw = []
    for path in sorted(args.runs.glob("*/*.json")):
        r = json.loads(path.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"] and r["layout"] == path.parent.name
        raw.append(r)
    write(args.out / "boundary.csv", raw, FIELDS + ["ring", "deep"])


def summarize(folder, picked):
    groups = defaultdict(dict)
    trials = read(folder / "boundary.csv")
    for r in trials:
        k = key(r)
        item = k, r["algorithm"]
        loss, ref = picked[item]
        spec = r["layout"], r["threads"], int(r["rep"])
        assert spec not in groups[item] and r["status"] in ("OK", "TIMEOUT")
        assert r["cap"] == "30" and r["limit"] == "0" and r["resident"] == "False"
        assert r["q"] == catalog[k]["q"] and r["mode"] == "safe_parallel"
        if ok(r):
            assert all(r[f] == ref[f] for f in FIELDS_TO_MATCH), r
            base, updates = report.audit[k[0]]
            assert int(r["input"]) == int(r["edges"]) == updates
            assert int(r["final"]) == base + active[k]
            assert int(r["jobs"]) == int(r["applied"]) == active[k]
        groups[item][spec] = r
    records = []
    for (k, a), (loss, ref) in picked.items():
        g = groups[k, a]
        assert len({r["node"] for r in g.values()}) == 1 and len(g) == (8 if loss else 4)
        d = dict(ds=k[0], size=k[1], rank=k[2], q=ref["q"], algorithm=a, reps32=3 if loss else 1)
        for v in VERSIONS:
            for t in TEAMS:
                rows = [g[v, t, i] for i in range(d["reps32"] if t == "32" else 1)]
                for field in ("ms", "search", "lag_ms"):
                    d[v + t + "_" + field] = (
                        median(float(r[field]) for r in rows) if all(map(ok, rows)) else ""
                    )
            d[v + "_scale"] = (
                ratio(d[v + "16_ms"], d[v + "32_ms"]) if d[v + "16_ms"] and d[v + "32_ms"] else ""
            )
        records.append(d)
    write(folder / "boundary-pairs.csv", records)
    print(len(trials), Counter(r["status"] for r in trials))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    for name in ("data", "runs", "before", "cycle"):
        parser.add_argument("--" + name, type=Path)
    args = parser.parse_args()
    picked = cases(args.out)
    if args.runs:
        run(args, picked)
    summarize(args.out, picked)
