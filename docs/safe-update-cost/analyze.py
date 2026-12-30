"""Audit one pair of fresh binaries. Keep censored timings out of speed ratios."""

import argparse
from collections import Counter, defaultdict
from itertools import product
import json
from pathlib import Path
from statistics import median
import sys

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "safe-update-balance"
sys.path.insert(0, str(PREVIOUS))
from results import (  # noqa: E402
    ENGINES, FIELDS, TEAMS, active, answer, catalog, eligible, key, read, validate, write,
)

# The historical helpers prepend their directories. Keep the current study
# first for local modules with shared names, including repeat and verify.
sys.path.insert(0, str(HERE))

COLUMNS = FIELDS + "visits peak build avoid handoff dense joins bindings terms alternate fallbacks".split()
LAYOUTS = ("auto", "cost")
CONFIGS = set(product(ENGINES, LAYOUTS, TEAMS))
METRICS = ("ms", "init", "search", "write", "span_ms", "tail", "wall", "lag_ms", "dcs_ms")


def export(root, dest):
    trials = []
    for layout in LAYOUTS:
        for file in (root / layout).glob("*.json"):
            r = json.loads(file.read_text())
            assert r["layout"] == layout and r["sha256"] == catalog[key(r)]["sha256"]
            trials.append(r)
    trials.sort(key=lambda r: (key(r), r["algorithm"], r["layout"], r["threads"]))
    write(dest / "trials.csv", trials, COLUMNS)


def results(r):
    return answer(r) + (int(r["wraps"] or 0), int(r["at_cap"] or 0))


def audit(rows, partial):
    historical = defaultdict(set)
    for r in read(PREVIOUS / "trials.csv"):
        if r["status"] == "OK":
            historical[key(r)].add(results(r))
    binaries = defaultdict(set)
    groups = defaultdict(dict)
    seen, prior = set(), set()
    for r in rows:
        k = key(r)
        a, layout, t = cfg = r["algorithm"], r["layout"], r["threads"]
        assert k in eligible and cfg in CONFIGS and cfg not in groups[k], (k, cfg)
        assert r["rep"] == "0" and r["node"] in ("0", "2", "4", "6")
        assert r["split"] == catalog[k]["split"] and r["kind"] == catalog[k]["kind"]
        assert validate(r) in ("OK", "TIMEOUT"), r
        groups[k][cfg] = r
        binaries[layout].add(r["binary"])
        if r["status"] != "OK":
            continue
        seen.add(k)
        assert float(r["ms"]) > 0 and float(r["prep"]) >= 0
        if active[k]:
            assert r["columns"] == layout and r["strategy"] in ("bits", "skip")
            assert r["shape"] == ("tree" if a == "tf" else "dag")
            assert 0 < int(r["active"]) <= int(t)
            assert r["wraps"] and r["at_cap"] and float(r["lag_ms"]) >= 0
            if layout == "cost":
                assert int(r["handoff"]) > 0 and int(r["visits"]) >= 0, (k, cfg, r)
                assert not int(r["joins"]) or int(r["dense"])
                if r["kernel"] in ("quotient", "separator"):
                    assert int(r["bindings"]) > 0
        if k in historical:
            assert historical[k] == {results(r)}, (k, cfg, historical[k], results(r))
            prior.add(k)
    if not partial:
        assert set(groups) == eligible and len(rows) == 15608
        assert len(binaries) == 2 and binaries["auto"] != binaries["cost"]
    assert all(len(v) == 1 for v in binaries.values())
    for k, g in groups.items():
        assert len({r["node"] for r in g.values()}) == 1
        answers = {results(r) for r in g.values() if r["status"] == "OK"}
        assert len(answers) <= 1, (k, answers)
        assert partial or set(g) == CONFIGS
    print(len(rows), Counter(r["status"] for r in rows), "answered", len(seen),
          "prior", len(prior), "new", len(seen - prior))
    return {k: g for k, g in groups.items() if set(g) == CONFIGS}


def ok(row):
    return row["status"] == "OK"


def speed(x, y):
    return round(x / y, 6) if y else ""


def sample(k):
    ds, size, rank = k
    if catalog[k]["valid"] != "ok":
        return "normalized"
    if not active[k]:
        return "inactive"
    return "development" if rank < 10 else "evaluation"


def detail(groups, dest):
    pairs, overflow = [], []
    for k, g in sorted(groups.items()):
        ds, size, rank = k
        meta = dict(ds=ds, size=size, rank=rank, q=catalog[k]["q"], subset=sample(k))
        success = next((r for r in g.values() if ok(r)), None)
        if success and (int(success["wraps"] or 0) or int(success["at_cap"] or 0)):
            overflow.append(dict(meta, pos=success["pos"], wraps=success["wraps"], at_cap=success["at_cap"],
                                 with_carries=int(success["pos"]) + (int(success["wraps"]) << 64)))
        for a, t in product(ENGINES, TEAMS):
            x, y = (g[a, v, t] for v in LAYOUTS)
            pair = ok(x) and ok(y)
            pairs.append(dict(meta, algorithm=a, threads=t, auto=x["status"], cost=y["status"],
                              auto_ms=x["ms"], cost_ms=y["ms"], auto_search=x["search"],
                              cost_search=y["search"], kernel=y["kernel"], strategy=y["strategy"],
                              speed=speed(float(x["ms"]), float(y["ms"])) if pair else "",
                              search_speed=speed(float(x["search"]), float(y["search"]))
                              if pair and x["search"] and y["search"] else ""))
    write(dest / "pairs.csv", pairs)
    write(dest / "overflow.csv", overflow, "ds size rank q subset pos wraps at_cap with_carries".split())


def summarize(groups, dest):
    summary, stages, coverage = [], [], []
    for ds in sorted({k[0] for k in groups}):
        for size in (*range(6, 11), "all"):
            inputs = {k: g for k, g in groups.items() if k[0] == ds and size in (k[1], "all")}
            for subset in ("normalized", "inactive", "development", "evaluation", "active", "all"):
                cells = [g for k, g in inputs.items() if subset in ("all", sample(k))
                         or (subset == "active" and sample(k) in ("development", "evaluation"))]
                if not cells:
                    continue
                for a in ENGINES:
                    meta = dict(ds=ds, size=size, subset=subset, algorithm=a)
                    common = [g for g in cells if all(ok(g[a, v, t]) for v, t in product(LAYOUTS, TEAMS))]
                    row = dict(meta, files=len(cells), common=len(common))
                    for t in TEAMS:
                        pairs = [(g[a, "auto", t], g[a, "cost", t]) for g in cells]
                        gained = sum(ok(y) and not ok(x) for x, y in pairs)
                        lost = sum(ok(x) and not ok(y) for x, y in pairs)
                        coverage.append(dict(meta, threads=t, files=len(cells),
                                             auto_ok=sum(ok(x) for x, _ in pairs),
                                             cost_ok=sum(ok(y) for _, y in pairs),
                                             gained=gained, lost=lost,
                                             both_timeout=sum(not ok(x) and not ok(y) for x, y in pairs)))
                        row["gained" + t], row["lost" + t] = gained, lost
                    for v in LAYOUTS:
                        for t in TEAMS:
                            both = [g[a, v, t] for g in common]
                            stage = dict(meta, layout=v, threads=t, common=len(common))
                            for m in METRICS:
                                values = [float(r[m]) for r in both if r[m]]
                                stage[m] = round(sum(values), 6) if values and len(values) == len(both) else ""
                            stages.append(stage)
                            row[v + t] = stage["ms"]
                            row[v + "_search" + t] = stage["search"]
                        for m in ("", "_search"):
                            row[v + m + "_scale"] = speed(row[v + m + "16"], row[v + m + "32"])
                        row[v + "_wins32"] = sum(float(g[a, v, "32"]["ms"]) < float(g[a, v, "16"]["ms"])
                                                 for g in common)
                    for t in TEAMS:
                        for m in ("", "_search"):
                            row["speed" + m + t] = speed(row["auto" + m + t], row["cost" + m + t])
                        ratios = [float(g[a, "auto", t]["ms"]) / float(g[a, "cost", t]["ms"])
                                  for g in common]
                        row["faster" + t] = sum(r > 1 for r in ratios)
                        row["median" + t] = round(median(ratios), 6) if ratios else ""
                    summary.append(row)
    write(dest / "summary.csv", summary)
    write(dest / "stages.csv", stages)
    write(dest / "coverage.csv", coverage)


def scaling(groups, dest):
    """Include newly completed files when measuring scaling within the new version."""
    output = []
    for ds in sorted({k[0] for k in groups}):
        for a in ENGINES:
            cells = [g for k, g in groups.items() if k[0] == ds and sample(k) == "evaluation"
                     and all(ok(g[a, "cost", t]) for t in TEAMS)]
            kernels = sorted({g[a, "cost", "32"]["kernel"] for g in cells})
            for kernel in ("all", *kernels):
                cases = [g for g in cells if kernel in ("all", g[a, "cost", "32"]["kernel"])]
                entry = dict(ds=ds, algorithm=a, kernel32=kernel, files=len(cases))
                entry["faster32"] = sum(float(g[a, "cost", "32"]["ms"]) < float(g[a, "cost", "16"]["ms"])
                                        for g in cases)
                for t in TEAMS:
                    runs = [g[a, "cost", t] for g in cases]
                    entry["under" + t] = sum(int(r["active"]) < int(t) for r in runs)
                    for metric in ("ms", "search", "init", "write"):
                        entry[metric + t] = round(sum(float(r[metric]) for r in runs), 6)
                for metric in ("ms", "search"):
                    entry[metric + "_scale"] = speed(entry[metric + "16"], entry[metric + "32"])
                output.append(entry)
    write(dest / "scaling.csv", output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    parser.add_argument("--export", type=Path)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    args.folder.mkdir(parents=True, exist_ok=True)
    if args.export:
        export(args.export, args.folder)
    groups = audit(read(args.folder / "trials.csv"), args.partial)
    if groups:
        detail(groups, args.folder)
        summarize(groups, args.folder)
        scaling(groups, args.folder)
