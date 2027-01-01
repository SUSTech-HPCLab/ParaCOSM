"""Repeat censored cases and compare both builds where forest slicing changed."""

import argparse
import json
from math import fsum
from pathlib import Path
from types import SimpleNamespace
from statistics import median
from collections import defaultdict

from audit import config, key, save, by_id, ok
from run import HERE, cases, read, measure, digest


def deciles(out, old):
    # Use historical time only. Sample the midpoint rank in each
    # decile of simple, connected files with relevant insertions.
    active = {key(r) for r in read(out / "trials.csv") if r["valid"] == "ok" and int(r.get("applied") or 0)}
    times = defaultdict(list)
    for i, r in old.items():
        if i[0] in active and ok(r):
            times[i[0]].append(float(r["ms"]))
    chosen = set()
    for ds in ("LS", "AZ", "LJ", "OK"):
        ordered = sorted((fsum(t), k) for k, t in times.items() if k[0] == ds and len(t) == 8)
        for d in range(10):
            chosen.add(ordered[((2 * d + 1) * len(ordered)) // 20][1])
    assert len(chosen) == 40
    return chosen


def selected(out, sample=False):
    old = by_id(read(HERE / "before.csv"))
    new = by_id(read(out / "trials.csv"))
    if sample:
        return old, new, set(), deciles(out, old)
    recovered = {key(r) for r in old.values() if r["status"] == "TIMEOUT"}
    changed = {key(r) for i, r in new.items() if ok(r) and ok(old[i]) and r["slices"] != old[i]["slices"]}
    return old, new, recovered, changed


def run(args):
    cpus = list(map(int, args.cpus.split(",")))
    assert len(cpus) == len({x // 2 for x in cpus}) == 32
    before, after, hard, changed = selected(args.out, args.sample)
    builds = {"before": (args.old, before), "after": (args.exe, after)}
    hashes = {name: digest(exe) for name, (exe, _) in builds.items()}
    for name, (_, trials) in builds.items():
        assert {r["binary"] for r in trials.values()} == {hashes[name]}
    for rep in range(args.rounds):
        for i, (row, engine, order) in enumerate(cases("LS,AZ,LJ,OK", "all")):
            k = key(row)
            if k in hard:
                labels = ["after"]
            elif k in changed:
                labels = ["before", "after"][:: (-1) ** (rep + i)]
            else:
                continue
            for threads in order[:: (-1) ** rep]:
                for name in labels:
                    opt = SimpleNamespace(data=args.data, exe=builds[name][0], out=args.raw / str(rep) / name)
                    opt.out.mkdir(parents=True, exist_ok=True)
                    measure(opt, row, engine, threads, cpus[:threads], hashes[name])


def tables(out, raw, sample=False):
    trials = "sample.csv" if sample else "repeat.csv"
    before, after, hard, changed = selected(out, sample)
    if raw:
        rows = []
        for f in sorted(raw.glob("*/*/*.json")):
            r = json.loads(f.read_text())
            r["cpus"] = ",".join(map(str, r["cpus"]))
            rows.append(dict(rep=f.parent.parent.name, build_id=f.parent.name, **r))
        save(out / trials, rows)
    else:
        rows = read(out / trials)
    reps = {int(r["rep"]) for r in rows}
    assert reps == set(range(len(reps))) and reps
    expected = {
        (b, i)
        for i in after
        for b in ("before", "after")
        if i[0] in changed or (i[0] in hard and b == "after")
    }
    for rep in reps:
        selected_rows = [r for r in rows if int(r["rep"]) == rep]
        assert (
            len(selected_rows) == len(expected)
            and {(r["build_id"], config(r)) for r in selected_rows} == expected
        )
        cpus = {r["cpus"] for r in selected_rows if int(r["threads"]) == 32}
        assert len(cpus) == 1
        full = next(iter(cpus)).split(",")
        assert len({int(c) // 2 for c in full}) == len(full) == 32
        for r in selected_rows:
            match = (after if r["build_id"] == "after" else before)[config(r)]
            assert r["cpus"].split(",") == full[: int(r["threads"])]
            assert ok(r) and all(
                str(r.get(c, "")) == match[c]
                for c in (
                    "binary",
                    "sha256",
                    "pos",
                    "changed",
                    "applied",
                    "input",
                    "final",
                    "mode",
                    "cap",
                    "limit",
                    "layout",
                    "kernel",
                    "slices",
                )
            )
    groups = defaultdict(list)
    for r in rows:
        groups[r["build_id"], config(r)].append(float(r["ms"]))
    stats = []
    for k in sorted(hard | changed):
        for name in ["after"] if k in hard else ["before", "after"]:
            ids = [i for i in after if i[0] == k and i[2] == 16]
            a, b = ([median(groups[name, (k, i[1], t)]) for i in ids] for t in (16, 32))
            stats.append(
                dict(
                    ds=k[0],
                    q=after[ids[0]]["q"],
                    rank=k[1],
                    build_id=name,
                    rounds=len(reps),
                    wins32=sum(x > y for x, y in zip(a, b)),
                    ms16=round(fsum(a) / len(a), 6),
                    ms32=round(fsum(b) / len(b), 6),
                    ratio=round(fsum(a) / fsum(b), 6),
                )
            )
    save(out / ("sample_means.csv" if sample else "confirm.csv"), stats)
    for r in stats:
        print(r["q"], r["build_id"], r["wins32"], *[round(r[k], 3) for k in ("ms16", "ms32", "ratio")])


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--raw", type=Path)
    parser.add_argument("--rounds", type=int, default=3)
    for name in ("data", "old", "exe"):
        parser.add_argument("--" + name, type=Path)
    parser.add_argument("--cpus")
    parser.add_argument("--sample", action="store_true")
    args = parser.parse_args()
    if args.exe:
        assert args.raw and args.old and args.data and args.cpus
        run(args)
    tables(args.out, args.raw, args.sample)
