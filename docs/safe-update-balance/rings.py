"""Compare the baseline and both adaptive builds on unicyclic inputs and controls."""

import argparse
from collections import Counter, defaultdict
import concurrent.futures
from itertools import product
import json
from pathlib import Path
import queue
import time
from types import SimpleNamespace

from results import (
    ENGINES,
    FIELDS,
    MANIFEST,
    STUDY,
    TEAMS,
    active,
    answer,
    catalog,
    key,
    ok,
    ratio,
    read,
    validate,
    write,
)
import matrix

VERSIONS = {"before": "byte", "first": "auto", "cycle": "auto"}


def peel(path):
    adj = defaultdict(set)
    for line in path.read_text().splitlines():
        if line.startswith("e "):
            _, u, v, _ = line.split()
            adj[u].add(v)
            adj[v].add(u)
    depth = 0
    while leaves := [u for u in adj if len(adj[u]) == 1]:
        for u in leaves:
            adj[adj[u].pop()].remove(u)
            del adj[u]
        depth += 1
    return len(adj), depth


def selection(data):
    graphs = {
        r["ds"]
        for r in read(MANIFEST / "audit.csv")
        if int(r["vlabels"]) > 16 and int(r["elabels"]) == 1
    }
    costs, complete, controls = Counter(), Counter(), Counter()
    for r in read(STUDY / "main.csv"):
        if r["algorithm"] in ENGINES:
            costs[key(r)] += float(r["wall"])
            complete[key(r)] += ok(r)
    picked = {}
    for k, r in sorted(catalog.items()):
        if r["valid"] != "ok":
            continue
        if k[0] in graphs and r["size"] == r["m"]:
            core, depth = peel(data / r["path"])
            if core >= 4 or (depth >= 4 and k[1] >= 8):
                picked[k] = "unicyclic"
                continue
        if active[k] and controls[k[:2]] < 3 and complete[k] == 4:
            controls[k[:2]] += 1
            picked[k] = "control"
    assert len(controls) == 20 and min(controls.values()) == 3
    print(
        Counter(picked.values()),
        "predicted CPU lane seconds",
        round(sum(costs[k] * 3 for k in picked)),
        flush=True,
    )
    return picked, costs


def run(args):
    picked, costs = selection(args.data)
    versions, layouts = {}, {}
    for name, layout in VERSIONS.items():
        folder = args.runs / name
        folder.mkdir(parents=True, exist_ok=True)
        layouts[folder] = layout
        exe = getattr(args, name)
        versions[name] = folder, exe, matrix.digest(exe)
    matrix.opts = SimpleNamespace(
        data=args.data, resident=False, mode="safe_parallel", limit=0, seconds=6, layouts=layouts
    )
    tasks = queue.Queue()
    assigned = defaultdict(list)
    for j, k in enumerate(sorted(picked, key=lambda k: -costs[k])):
        path = args.runs / f"{k[0]}-{k[1]}-{k[2]}.lane"
        if path.exists():
            assigned[int(path.read_text())].append((j, k, path))
        else:
            tasks.put((j, k, path))

    def lane(i):
        # Start only after all primary measurements on this socket pair.
        if args.wait_log:
            while not any(
                line.startswith(f"paired {i} ")
                and len(line.split()) > 3
                and line.split()[2] == line.split()[3]
                for line in args.wait_log.read_text().splitlines()
            ):
                time.sleep(10)
        print("ready", i, flush=True)
        while True:
            try:
                j, k, path = assigned[i].pop() if assigned[i] else tasks.get_nowait()
            except queue.Empty:
                break
            path.write_text(str(i))
            for a, engine in enumerate(ENGINES[:: (-1) ** (j % 2)]):
                for b, t in enumerate(TEAMS[:: (-1) ** ((j // 2 + a) % 2)]):
                    order = list(versions)[:: (-1) ** ((a + b + j // 4) % 2)]
                    start = (a + b + j) % len(order)
                    for v in order[start:] + order[:start]:
                        matrix.run(2 * i, catalog[k], engine, int(t), 0, {}, versions[v])
            print("completed", i, k, flush=True)

    with concurrent.futures.ThreadPoolExecutor(4) as pool:
        list(pool.map(lane, range(4)))
    raw = []
    for file in sorted(args.runs.glob("*/*.json")):
        r = json.loads(file.read_text())
        assert r["sha256"] == catalog[key(r)]["sha256"]
        raw.append(dict(r, variant=file.parent.name, cohort=picked[key(r)]))
    assert len(raw) == 12 * len(picked)
    write(args.out / "rings.csv", raw, ["cohort", "variant", "ring", "deep"] + FIELDS)


def summarize(folder):
    ref = defaultdict(set)

    def check(r):
        ref[key(r)].add(answer(r) + (int(r["wraps"] or 0), int(r["at_cap"] or 0)))
        assert len(ref[key(r)]) == 1, (key(r), ref[key(r)])

    for r in read(folder / "trials.csv"):
        if ok(r):
            check(r)
    rows = read(folder / "rings.csv")
    groups = defaultdict(dict)
    binaries = defaultdict(set)
    for r in rows:
        v = r["variant"]
        g = groups[key(r)]
        spec = (v, r["algorithm"], r["threads"])
        assert spec not in g and validate(r) in ("OK", "TIMEOUT")
        assert r["layout"] == VERSIONS[v] and r["rep"] == "0"
        binaries[v].add(r["binary"])
        g[spec] = r
        if ok(r):
            check(r)
            if v == "cycle" and (r["ring"] == "1" or r["deep"] == "1"):
                assert r["cohort"] == "unicyclic"
    assert all(len(s) == 1 for s in binaries.values()) and len(set.union(*binaries.values())) == 3
    cohorts = defaultdict(list)
    for k, g in sorted(groups.items()):
        assert set(g) == set(product(VERSIONS, ENGINES, TEAMS))
        assert len({(r["node"], r["cohort"]) for r in g.values()}) == 1
        cohort = g["before", "tf", "16"]["cohort"]
        for d, s in [(k[0], k[1]), (k[0], 0)]:
            cohorts[cohort, d, s].append(g)
    assert all(len(cohorts["control", d, s]) == 3 for d, s, _ in catalog)
    records = []
    for (scope, d, s), cases in sorted(cohorts.items()):
        for a in ENGINES:
            common = [g for g in cases if all(ok(g[v, a, t]) for v, t in product(VERSIONS, TEAMS))]
            for v in VERSIONS:
                row = dict(
                    cohort=scope,
                    ds=d,
                    size=s,
                    algorithm=a,
                    variant=v,
                    n=len(cases),
                    paired6=len(common),
                )
                for t in TEAMS:
                    row["ok" + t] = sum(ok(g[v, a, t]) for g in cases)
                    for field in ["ms", "init", "search", "write", "lag_ms", "wall"]:
                        values = [g[v, a, t][field] for g in common]
                        row[field + t] = (
                            round(sum(map(float, values)), 6) if values and all(values) else ""
                        )
                row["scale"] = ratio(row["ms16"], row["ms32"])
                records.append(row)
    write(folder / "ring-summary.csv", records)
    print(len(rows), Counter(r["status"] for r in rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    for arg in ("data", "runs", "wait-log", *VERSIONS):
        parser.add_argument("--" + arg, type=Path)
    args = parser.parse_args()
    if args.runs:
        run(args)
    summarize(args.out)
