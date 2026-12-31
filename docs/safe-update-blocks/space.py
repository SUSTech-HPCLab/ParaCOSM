"""Change just the logical temporary arena. Pick files from archived timeouts."""
import argparse
from collections import defaultdict
from itertools import product
import json
import os
from pathlib import Path
from types import SimpleNamespace

from study import BUDGET, prior, read, write
from sweep import catalog, key, matrix, TEAMS

BUDGETS = ("64", "2048")


def choose():
    return sorted(key(r) for r in read(BUDGET / "trials.csv")
                  if r["ds"] == "LS" and r["size"] in ("9", "10") and r["algorithm"] == "tf"
                  and r["threads"] == "32" and r["variant"] == "work" and r["status"] == "TIMEOUT")


def measure(data, root, dest):
    exe = root / "space"
    configs = {}
    for mb in BUDGETS:
        folder = root / ("space-" + mb)
        folder.mkdir(exist_ok=True)
        configs[mb] = folder, exe, matrix.digest(exe)
    matrix.opts = SimpleNamespace(data=data, mode="safe_parallel", resident=False, spare=True,
                                  limit=0, seconds=6, layouts={c[0]: "cost" for c in configs.values()})
    for i, k in enumerate(choose()):
        for j, t in enumerate((16, 32)[::(-1)**i]):
            for mb in BUDGETS[::(-1)**(i+j)]:
                os.environ["FILL_MIB"] = mb
                matrix.run(0, catalog[k], "tf", t, 0, {}, configs[mb])
    rows = []
    for mb, (folder, _, _) in configs.items():
        for p in sorted(folder.glob("*.json")):
            rows.append(dict(json.loads(p.read_text()), variant=mb))
    write(dest / "space-trials.csv", rows, prior.FIELDS)


def report(dest):
    cases = choose()
    results = {}
    answers = defaultdict(set)
    digests = {f: h for h, f in (line.split() for line in (dest / "binaries.sha256").read_text().splitlines())}
    for r in read(dest / "trials.csv"):
        if r["status"] == "OK":
            answers[key(r)].add(prior.signature(r))
    for r in read(dest / "space-trials.csv"):
        k, mb, t = key(r), r["variant"], r["threads"]
        assert r["node"] == "0" and r["algorithm"] == "tf" and r["layout"] == "cost"
        assert r["binary"] == digests["space"] and catalog[k]["sha256"] == r["sha256"]
        assert prior.validate(r) in ("OK", "TIMEOUT")
        if r["status"] == "OK":
            assert int(r["fill_bytes"]) <= int(mb)*2**20
            answers[k].add(prior.signature(r))
            assert len(answers[k]) == 1
        assert (k,mb,t) not in results
        results[k,mb,t] = r
    assert set(results) == set(product(cases, BUDGETS, TEAMS))
    rows = []
    for mb, t in product(BUDGETS, TEAMS):
        done = [results[k,mb,t] for k in cases if results[k,mb,t]["status"] == "OK"]
        using = [r for r in done if int(r["eliminated"])]
        rows.append(dict(arena_mib=mb, threads=t, total=len(cases), ok=len(done),
                         blocked=len(using), other=len(done)-len(using),
                         peak_fill=max((int(r["fill_bytes"]) for r in done), default=0),
                         peak_rss_kb=max((int(r["rss_kb"]) for r in done), default=0)))
        print(rows[-1])
    write(dest / "space.csv", rows)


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
