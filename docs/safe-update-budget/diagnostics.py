"""Sensitivity checks for duplicate inputs, reference drift and long searches."""
from itertools import product
from pathlib import Path
import argparse

from analyze import (DATASETS, ENGINES, ENGINES_ALL, TEAMS, SOURCES, RINGS, catalog,
                     active, audit, key, ok, compare, read, write)


def numbered(dest):
    seen = set()
    keep = set()
    records = read(dest / "identities.csv")
    assert len(records) == len(active) and {key(r) for r in records} == set(active)
    for r in sorted(records, key=key):
        k = key(r)
        assert r["sha256"] == catalog[k]["sha256"] and r["q"] == catalog[k]["q"]
        assert len(r["numbered"]) == 64
        code = k[0], k[1], r["numbered"]
        if code not in seen:
            seen.add(code)
            keep.add(k)
    return keep


def report(data, dest):
    history = {(key(r), r["algorithm"], r["threads"]): r
               for r in read(RINGS / "trials.csv") if r["variant"] == "work"}
    keep = numbered(dest)
    controls, actions, tails = [], [], []
    for ds, t in product((*DATASETS, "all"), TEAMS):
        subset = [(k, a) for k in sorted(data) for a in ENGINES if ds in (k[0], "all")]
        for name in ("unique", "fresh", "history", "drift", "test_split"):
            pairs = []
            recovered = lost = available = 0
            for k, a in subset:
                if name == "unique" and k not in keep:
                    continue
                if name == "test_split" and catalog[k]["split"] != "test":
                    continue
                if name in ("fresh", "drift") and a not in ENGINES[:2]:
                    continue
                available += 1
                before = {s: (history[k, a, s] if name in ("drift", "history")
                              else data[k]["ref", a, s]) for s in TEAMS}
                after = {s: data[k]["ref" if name == "drift" else "work", a, s] for s in TEAMS}
                recovered += before[t]["status"] != "OK" and after[t]["status"] == "OK"
                lost += before[t]["status"] == "OK" and after[t]["status"] != "OK"
                if all(b[s]["status"] == "OK" for s, b in product(TEAMS, (before, after))):
                    pairs.append((before[t], after[t]))
            controls.append(dict(ds=ds, threads=t, group=name, total=available, recovered=recovered,
                                 lost=lost, **compare(pairs)))
        for engine in ENGINES_ALL:
            g = [(k, a) for k, a in subset if engine in (a, "all")]
            done = [data[k]["work", a, t] for k, a in g if ok(data[k], ("work", a, t))]
            stats = dict(ds=ds, algorithm=engine, threads=t, total=len(g), ok=len(done))
            for name in ("paired_samples", "fallbacks", "alternate", "label_pairs", "merged_terms",
                         "rerooted", "lifted", "sparse_cores", "slices"):
                values = [int(r[name] or 0) for r in done]
                stats[name + "_cases"] = sum(x > int(name == "slices") for x in values)
                stats[name + "_sum"] = sum(values)
            actions.append(stats)
        if ds == "all":
            continue
        for k, a in subset:
            group = data[k]
            if not ok(group, *product(SOURCES, [a], TEAMS)):
                continue
            old, new = (group[v, a, t] for v in SOURCES)
            tails.append(dict(ds=ds, size=k[1], rank=k[2], q=catalog[k]["q"], algorithm=a,
                              threads=t, old_kernel=old["kernel"], kernel=new["kernel"],
                              old_ms=old["ms"], new_ms=new["ms"], old_search=old["search"],
                              new_search=new["search"], fallbacks=new["fallbacks"],
                              saved_ms=round(float(old["ms"])-float(new["ms"]), 4),
                              saved_search=round(float(old["search"])-float(new["search"]), 4)))
    write(dest / "controls.csv", controls)
    write(dest / "decisions.csv", actions)
    write(dest / "tails.csv", sorted(tails, key=lambda r: r["saved_search"]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    args = parser.parse_args()
    report(audit(read(args.dest / "trials.csv"), partial=False), args.dest)
