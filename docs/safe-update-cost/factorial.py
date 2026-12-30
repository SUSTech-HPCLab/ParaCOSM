"""Separate column and donation policies while holding all other kernels fixed."""

import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import COLUMNS, ENGINES, TEAMS, audit, catalog, key, ok, read, results, sample, validate, write
import matrix

TREATMENTS = ("cost", "old-index", "old-both", "old-split")


def lanes(groups):
    # Select only complete evaluation files. The first stratum exercises
    # a change in the DCS choice. The second stresses subtree donation.
    # Keep one unchanged choice if neither is available in this cell.
    cells = defaultdict(list)
    for k, g in sorted(groups.items()):
        if sample(k) == "evaluation" and all(ok(r) for r in g.values()):
            cells[k[:2]].append(k)
    selected = {}
    for keys in cells.values():
        def changed(k):
            return any(groups[k][a, "auto", t]["strategy"] != groups[k][a, "cost", t]["strategy"]
                       for a in ENGINES for t in TEAMS)

        def splits(k):
            return sum(int(groups[k][a, "cost", t]["splits"]) for a in ENGINES for t in TEAMS)

        flip = next((k for k in keys if changed(k)), None)
        if flip:
            selected[flip] = "changed"
        heavy = max(keys, key=splits)
        if splits(heavy):
            selected[heavy] = "split" if heavy != flip else "both"
        elif not flip:
            selected[keys[0]] = "control"
    loads, channels = [0.0] * 4, [[] for _ in range(4)]

    def cost(k):
        return sum(float(r["wall"]) for r in groups[k].values() if r["layout"] == "cost")

    for k in sorted(selected, key=cost, reverse=True):
        i = loads.index(min(loads))
        channels[i].append(k)
        loads[i] += cost(k)
    return selected, channels, loads


def check(rows, groups, reps, dest):
    selected, channels, _ = lanes(groups)
    by_cfg = defaultdict(list)
    assert len({r["binary"] for r in rows}) == 1
    for r in rows:
        k, a, v, t = key(r), r["algorithm"], r["layout"], r["threads"]
        assert k in channels[int(r["node"]) // 2] and v in TREATMENTS
        assert validate(r) in ("OK", "TIMEOUT"), r
        if ok(r):
            ref = groups[k][a, "cost", t]
            index = "auto" if v in ("old-index", "old-both") else "cost"
            assert results(r) == results(ref) and r["kernel"] == ref["kernel"], (k, a, v, t)
            assert r["strategy"] == groups[k][a, index, t]["strategy"], (k, a, v, t)
        by_cfg[k, a, t, v].append(r)
    summary = []
    for k in sorted(selected):
        for a in ENGINES:
            for t in TEAMS:
                row = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], reason=selected[k],
                           algorithm=a, threads=t, old=groups[k][a, "auto", t]["strategy"],
                           new=groups[k][a, "cost", t]["strategy"])
                for v in TREATMENTS:
                    group = by_cfg[k, a, t, v]
                    assert sorted(int(r["rep"]) for r in group) == list(range(reps))
                    row[v + "_ok"] = sum(map(ok, group))
                    for metric in ("ms", "search", "dcs_ms", "splits", "lag_ms"):
                        row[v + "_" + metric] = median(float(r[metric]) for r in group) if all(map(ok, group)) else ""
                summary.append(row)
    write(dest / "factorial-summary.csv", summary)
    # Same engine, input and team across all treatments. A single timeout
    # drops the whole cell from the corresponding time comparison.
    impact = []
    strata = {
        "all": lambda r: True,
        "index-changed": lambda r: r["old"] != r["new"],
        "split": lambda r: r["reason"] in ("split", "both"),
    }
    for t in TEAMS:
        for stratum, include in strata.items():
            candidates = [r for r in summary if r["threads"] == t and include(r)]
            complete = [r for r in candidates if all(r[v + "_ms"] != "" for v in TREATMENTS)]
            for v in TREATMENTS:
                row = dict(threads=t, stratum=stratum, cells=len(candidates), complete=len(complete), mode=v)
                for m in ("ms", "search", "dcs_ms", "splits", "lag_ms"):
                    row[m] = round(sum(r[v + "_" + m] for r in complete), 6)
                ref = sum(r["cost_ms"] for r in complete)
                row["relative_to_cost"] = round(row["ms"] / ref, 6) if ref else ""
                impact.append(row)
    write(dest / "factorial-impact.csv", impact)


def main():
    parser = argparse.ArgumentParser()
    for arg in ("data", "exe", "trials", "out"):
        parser.add_argument(arg, type=Path)
    parser.add_argument("--reps", type=int, default=3)
    parser.add_argument("--estimate", action="store_true")
    args = parser.parse_args()
    groups = audit(read(args.trials), partial=False)
    selected, channels, loads = lanes(groups)
    print("inputs", len(selected), "lane seconds estimate", [round(4 * args.reps * s) for s in loads], flush=True)
    if args.estimate:
        return
    layouts = {args.out / name: name for name in TREATMENTS}
    versions = []
    for folder in layouts:
        folder.mkdir(parents=True, exist_ok=True)
        versions.append((folder, args.exe, matrix.digest(args.exe)))
    matrix.opts = SimpleNamespace(data=args.data, resident=False, mode="safe_parallel",
                                  limit=0, seconds=6, layouts=layouts)

    def lane(i):
        for j, k in enumerate(channels[i]):
            for rep in range(args.reps):
                offset = i + j + rep
                for a, algo in enumerate(ENGINES[::(-1)**(offset % 2)]):
                    for b, t in enumerate((16, 32)[::(-1)**((offset + a) % 2)]):
                        idx = (offset + a + 2 * b) % 4
                        for version in (versions[idx:] + versions[:idx])[::(-1)**((rep + a + b) % 2)]:
                            matrix.run(2 * i, catalog[k], algo, t, rep, {}, version)

    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    rows = []
    for folder in layouts:
        for p in folder.glob("*.json"):
            r = json.loads(p.read_text())
            assert r["layout"] == layouts[folder] and r["sha256"] == catalog[key(r)]["sha256"]
            rows.append(r)
    rows.sort(key=lambda r: (key(r), r["algorithm"], r["threads"], r["rep"], r["layout"]))
    write(args.out / "factorial.csv", rows, COLUMNS)
    check(read(args.out / "factorial.csv"), groups, args.reps, args.out)


if __name__ == "__main__":
    main()
