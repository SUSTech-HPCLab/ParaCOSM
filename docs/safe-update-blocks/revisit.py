"""Check both tails of measured LiveJournal initialization changes on the original CPUs."""
import argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from study import analyze, prior, read, write
from sweep import key, matrix, catalog, TEAMS

VERSIONS = ("ref", "work")
REPS = 3


def cases(dest):
    groups = analyze.audit(read(dest / "trials.csv"), False)
    selected = {}
    for k, group in sorted(groups.items()):
        if k[0] != "LJ":
            continue
        for a in analyze.ENGINES:
            for t in TEAMS:
                pair = [group[v, a, t] for v in VERSIONS]
                if any(r["status"] != "OK" for r in pair):
                    continue
                old, new = pair
                if abs(float(old["init"])-float(new["init"])) > 100:
                    selected[k, a, t] = pair
    return selected


def run(dest, data, root, chosen):
    configs = {}
    for v, exe in zip(VERSIONS, ("before", "release")):
        folder = root / ("revisit-" + v)
        folder.mkdir(exist_ok=True)
        configs[v] = folder, root / exe, matrix.digest(root / exe)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0, seconds=12,
                                  layouts={c[0]: "cost" for c in configs.values()})

    def lane(i):
        for j, (k, a, t) in enumerate(chosen):
            if int(prior.LOCATIONS[k]) != i:
                continue
            for rep in range(REPS):
                for v in VERSIONS[::(-1)**(j + rep)]:
                    matrix.run(i, catalog[k], a, int(t), rep, {}, configs[v])

    with ThreadPoolExecutor(4) as executor:
        list(executor.map(lane, (0, 2, 4, 6)))
    rows = []
    for v, (folder, _, _) in configs.items():
        for p in sorted(folder.glob("*.json")):
            rows.append(dict(json.loads(p.read_text()), variant=v))
    write(dest / "revisit-trials.csv", rows, prior.FIELDS)


def report(dest, chosen):
    runs = defaultdict(dict)
    for r in read(dest / "revisit-trials.csv"):
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["variant"]
        assert r["sha256"] == catalog[k]["sha256"] and prior.LOCATIONS[k] == r["node"]
        ref = chosen[k, a, t][VERSIONS.index(v)]
        assert r["binary"] == ref["binary"] and r["layout"] == "cost"
        assert prior.validate(r, seconds=12) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert prior.signature(r) == prior.signature(ref)
        group = runs[k, a, t]
        index = (v, int(r["rep"]))
        assert index not in group
        group[index] = r
    assert set(runs) == set(chosen)
    rows = []
    for (k, a, t), pair in chosen.items():
        group = runs[k, a, t]
        assert set(group) == {(v, i) for v in VERSIONS for i in range(REPS)}
        item = dict(ds=k[0], size=k[1], rank=k[2], q=pair[0]["q"], node=pair[0]["node"],
                    algorithm=a, threads=t)
        for v, r in zip(VERSIONS, pair):
            ok = [group[v, i] for i in range(REPS) if group[v, i]["status"] == "OK"]
            item[v + "_ok"] = len(ok)
            for name in ("init", "ms", "search", "wall"):
                item[v + "_" + name] = r[name]
                item[v + "_repeat_" + name] = (median(float(row[name]) for row in ok)
                                               if len(ok) == REPS else "")
        rows.append(item)
    write(dest / "revisit.csv", rows)
    for t in TEAMS:
        good = [r for r in rows if r["threads"] == t and r["ref_ok"] == r["work_ok"] == REPS]
        for metric in ("init", "repeat_init", "ms", "repeat_ms"):
            print(t, len(good), metric, *(round(sum(float(r[v+"_"+metric]) for r in good), 2)
                                         for v in VERSIONS))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    parser.add_argument("--data", type=Path)
    parser.add_argument("--root", type=Path)
    args = parser.parse_args()
    chosen = cases(args.dest)
    if args.data:
        run(args.dest, args.data, args.root, chosen)
    report(args.dest, chosen)
