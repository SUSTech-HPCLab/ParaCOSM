"""Revisit every OK -> TIMEOUT transition. Keep full-stream results unchanged."""
import argparse
from collections import defaultdict
import json
from pathlib import Path
from statistics import median
from types import SimpleNamespace

from analyze import RINGS, SOURCES, ENGINES, EXTRA, prior, key, read, write, catalog
from sweep import matrix

REPS = 5


def measure(data, root, out):
    before = {(key(r), r["algorithm"], r["threads"]): r for r in read(RINGS / "trials.csv")
              if r["variant"] == "work" and r["algorithm"] in ENGINES[2:]}
    for p in (root / "ref").glob("*.json"):
        r = json.loads(p.read_text())
        before[key(r), r["algorithm"], str(r["threads"])] = r
    targets = []
    for p in (root / "work").glob("*.json"):
        r = json.loads(p.read_text())
        idx = key(r), r["algorithm"], str(r["threads"])
        if r["status"] == "TIMEOUT" and before[idx]["status"] == "OK":
            targets.append(idx)
    configs = {}
    for v, exe in zip(SOURCES, ("before", "release")):
        folder = root / ("loss-" + v)
        folder.mkdir(exist_ok=True)
        configs[v] = (folder, root / exe, matrix.digest(root / exe))
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, limit=0,
                                  seconds=24, layouts={c[0]: "cost" for c in configs.values()}, spare=True)
    for k, a, t in sorted(targets):
        for rep in range(REPS):
            for v in SOURCES[::(-1)**(k[2]+rep+ENGINES.index(a))]:
                matrix.run(0, catalog[k], a, int(t), rep, {}, configs[v])
    rows = []
    for v, (folder, _, _) in configs.items():
        for p in sorted(folder.glob("*.json")):
            rows.append(dict(json.loads(p.read_text()), variant=v))
    write(out / "loss-trials.csv", rows, list(dict.fromkeys(prior.FIELDS + EXTRA)))


def report(dest):
    old = {key(r): prior.signature(r) for r in read(RINGS / "trials.csv")
           if r["variant"] == "work" and r["status"] == "OK"}
    records = read(dest / "trials.csv")
    old.update({key(r): prior.signature(r) for r in records if r["status"] == "OK"})
    hashes = {r["variant"]: r["binary"] for r in records}
    losses = {(key(r), r["algorithm"], r["threads"]) for r in read(dest / "transitions.csv")
              if r["after"] == "TIMEOUT"}
    groups = defaultdict(dict)
    for r in read(dest / "loss-trials.csv"):
        k, a, t, v = key(r), r["algorithm"], r["threads"], r["variant"]
        assert r["sha256"] == catalog[k]["sha256"] and r["node"] == "0"
        assert r["layout"] == "cost" and r["binary"] == hashes[v]
        assert prior.validate(r, seconds=24) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert prior.signature(r) == old[k]
        g = groups[k, a, t]
        item = v, int(r["rep"])
        assert item not in g
        g[item] = r
    assert set(groups) == losses, set(groups) ^ losses
    rows = []
    for (k, a, t), runs in sorted(groups.items()):
        row = dict(ds=k[0], size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a, threads=t)
        assert len(runs) == REPS * len(SOURCES)
        for v in SOURCES:
            done = [runs[v, i] for i in range(REPS) if runs[v, i]["status"] == "OK"]
            row[v + "_ok"] = len(done)
            row[v + "_under6s"] = sum(float(r["ms"]) < 6000 for r in done)
            for name in ("ms", "search", "init", "lag_ms", "splits", "fallbacks"):
                row[v + "_" + name] = (median(float(r[name]) for r in done) if len(done) == REPS else "")
        rows.append(row)
        print(k, a, t, row["ref_ms"], row["work_ms"])
    if rows:
        write(dest / "losses.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    p.add_argument("--data", type=Path)
    p.add_argument("--root", type=Path)
    args = p.parse_args()
    if args.data:
        measure(args.data, args.root, args.dest)
    else:
        report(args.dest)
