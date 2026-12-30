"""Select extremes from the primary evaluation and repeat fresh pairs with a longer limit."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import (COLUMNS, ENGINES, LAYOUTS, TEAMS, active, audit, catalog, key, ok,
                     read, results, sample, validate, write)
import matrix


def choose(groups):
    buckets = defaultdict(list)
    for k in sorted(groups):
        if sample(k) != "evaluation":
            continue
        g = groups[k]
        for a in ENGINES:
            for t in TEAMS:
                x, y = (g[a, v, t] for v in LAYOUTS)
                if ok(x) and ok(y):
                    delta = float(y["ms"]) - float(x["ms"])
                    category, impact = ("slower" if delta > 0 else "faster"), abs(delta)
                elif ok(x) != ok(y):
                    category = "lost" if ok(x) else "gained"
                    impact = 6000 - float((x if ok(x) else y)["ms"])
                else:
                    continue
                buckets[k[0], a, category].append((impact, k))
    chosen = defaultdict(list)
    for (_, a, reason), values in sorted(buckets.items()):
        cases = sorted({k for _, k in values}) if reason == "lost" else [max(values)[1]]
        for k in cases:
            chosen[k, a].append(reason)
    return chosen


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "before", "after", "trials", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--seconds", type=int, default=12)
    args = parser.parse_args()
    groups = audit(read(args.trials), partial=False)
    chosen = choose(groups)
    layouts = {args.out / name: name for name in LAYOUTS}
    versions = []
    for folder, exe in zip(layouts, (args.before, args.after)):
        folder.mkdir(parents=True, exist_ok=True)
        versions.append((folder, exe, matrix.digest(exe)))
    matrix.opts = SimpleNamespace(
        data=args.data, resident=False, mode="safe_parallel", limit=0, seconds=args.seconds, layouts=layouts
    )
    lanes = [[] for _ in range(4)]
    for k, a in chosen:
        lane_id = int(groups[k][a, "cost", "32"]["node"]) // 2
        lanes[lane_id].append((k, a))
    print("repeat inputs per lane", list(map(len, lanes)), flush=True)

    def lane(i):
        for j, (k, a) in enumerate(lanes[i]):
            for rep in range(1, args.reps + 1):
                for b, t in enumerate((16, 32)[::(-1)**((i + j + rep) % 2)]):
                    for version in versions[::(-1)**((j + rep + b) % 2)]:
                        matrix.run(2 * i, catalog[k], a, t, rep, {}, version)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    rows = []
    for folder in layouts:
        for p in folder.glob("*.json"):
            r = {k: str(v) for k, v in json.loads(p.read_text()).items()}
            assert r["layout"] == layouts[folder] and r["cap"] == str(args.seconds)
            assert r["sha256"] == catalog[key(r)]["sha256"]
            rows.append(r)
    rows.sort(key=lambda r: (key(r), r["algorithm"], r["rep"], r["layout"], r["threads"]))
    write(args.out / "repeat.csv", rows, COLUMNS)
    check(read(args.out / "repeat.csv"), groups, chosen, args.reps, args.seconds, args.out)


def check(rows, groups, chosen, reps, seconds, dest):
    trials = defaultdict(list)
    for r in rows:
        k, a, v, t = key(r), r["algorithm"], r["layout"], r["threads"]
        ref = groups[k][a, v, t]
        assert (k, a) in chosen and r["node"] == ref["node"] and r["binary"] == ref["binary"]
        assert int(r["cap"]) == seconds
        assert validate(r, seconds=seconds) in ("OK", "TIMEOUT")
        if ok(r):
            assert int(r["applied"]) == active[k]
            assert {results(x) for x in groups[k].values() if ok(x)} == {results(r)}
        trials[k, a, v, t].append(r)
    summary = []
    for (k, a), reasons in chosen.items():
        for t in TEAMS:
            row = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"],
                       algorithm=a, threads=t, reason="+".join(reasons))
            for v in LAYOUTS:
                records = trials[k, a, v, t]
                assert sorted(int(r["rep"]) for r in records) == list(range(1, reps + 1))
                success = [r for r in records if ok(r)]
                row[v + "_ok"] = len(success)
                row[v + "_ms"] = median(float(r["ms"]) for r in success) if len(success) == reps else ""
            summary.append(row)
    write(dest / "repeat-summary.csv", summary)


if __name__ == "__main__":
    main()
