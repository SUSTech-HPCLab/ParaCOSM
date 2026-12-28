"""Compare filters and runtime policy on the same completed inputs."""

import argparse
import csv
import os
from pathlib import Path
import statistics as st
from itertools import product

here = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("--cross", type=Path, default=here.parent / "safe-update-cross")
p.add_argument("--data", type=Path, default=here)
p.add_argument("--out", type=Path, default=here)
args = p.parse_args()
out = args.out.resolve()
data = args.data.resolve()
out.mkdir(exist_ok=True, parents=True)
os.chdir(args.cross)
import adapt_stats as a

answers = {}
hashes = {}


def validate(path):
    groups = a.load_all(path, answers)
    nodes = {}
    for r in a.read(path):
        assert hashes.setdefault(r["binary"], r["exe"]) == r["exe"]
        assert nodes.setdefault(a.key(r), r["node"]) == r["node"]
    return groups


def policy(file):
    groups = validate(file)
    for (variant, t), exp in sorted(groups.items()):
        sel = groups["switchf", t]
        assert sorted(exp) == sorted(sel) and all(set(sel[k]) == set(exp[k]) for k in exp)
        active = [k for k in exp if a.applied[k]]
        done = {k for k in active if a.ms(sel, k)}
        other = {k for k in active if a.ms(exp, k)}
        paired = {k for k in done if a.ms(sel, k, "paired_samples") > 0}
        for group, included in [("active", set(active)), ("sampled", paired)]:
            keys = sorted(included & done & other)
            row = dict(
                run=file.stem,
                variant=variant,
                t=t,
                group=group,
                files=len(included),
                both=len(keys),
                adaptive_only=len(included & (done - other)),
                control_only=len(included & (other - done)),
                neither=len(included - (done | other)),
            )
            if keys:
                for tag, g in [("control", exp), ("adaptive", sel)]:
                    for f in ["ms", "search", "init", "write"]:
                        row[tag + "_" + f] = sum(a.ms(g, k, f) for k in keys)
                for f in ["ms", "search"]:
                    denom = row["adaptive_" + f]
                    if denom:
                        row[f + "_speed"] = row["control_" + f] / denom
                    ratios = [a.ms(exp, k, f) / a.ms(sel, k, f) for k in keys if a.ms(sel, k, f)]
                    if ratios:
                        row[f + "_median"] = st.median(ratios)
                        row[f + "_wins"] = sum(x > 1 for x in ratios)
            yield row


def counters(groups):
    for ds, t in product(("AZ", "LJ", "LS", "OK"), (16, 32)):
        g = groups["switchf", t]
        eligible = [
            k for k in g if k[0] == ds and k[2] >= 10 and a.catalog[k]["valid"] == "ok" and a.applied[k]
        ]
        for n in [0, *range(6, 11)]:
            subset = [k for k in eligible if not n or k[1] == n]
            complete = [k for k in subset if a.ms(g, k)]

            def total(field):
                return sum(a.ms(g, k, field) for k in complete)

            def count(field):
                return sum(a.ms(g, k, field) > 0 for k in complete)

            if subset:
                yield dict(
                    ds=ds,
                    t=t,
                    size=n or "all",
                    active=len(subset),
                    complete=len(complete),
                    sampled_files=count("paired_samples"),
                    sampled_pairs=total("paired_samples"),
                    trained_files=count("trained"),
                    trained=total("trained"),
                    alternate_files=count("alternate"),
                    alternate=total("alternate"),
                    fallback_files=count("fallbacks"),
                    fallbacks=total("fallbacks"),
                )


def phases(groups):
    for ds in ("AZ", "LJ", "LS", "OK"):
        g = groups["switchf", 32]
        for n in [0, *range(6, 11)]:
            eligible = [
                k
                for k in g
                if k[0] == ds
                and k[2] >= 10
                and a.catalog[k]["valid"] == "ok"
                and (not n or k[1] == n)
                and a.applied[k]
            ]
            common = [k for k in eligible if all(a.ms(o, k) for o in groups.values())]
            for stage in ("ms", "init", "search", "span_ms", "write", "tail"):
                if not common:
                    continue
                row = dict(ds=ds, size=n or "all", metric=stage, eligible=len(eligible), common=len(common))
                for (b, t), o in groups.items():
                    key = ("old" if b == "goldf" else "new") + str(t)
                    row[key] = st.mean(a.ms(o, k, stage) for k in common)
                for metric, x, y in [
                    ("speed16", "old16", "new16"),
                    ("speed32", "old32", "new32"),
                    ("old_scale", "old16", "old32"),
                    ("new_scale", "new16", "new32"),
                ]:
                    if row[y]:
                        row[metric] = row[x] / row[y]
                yield row


def previous():
    with open("regressions.csv") as f:
        old = {a.key(r) for r in csv.DictReader(f)}
    for name in ["rtoldaz", "rtoldls"]:
        groups = validate(data / (name + ".csv"))
        for t in [16, 32]:
            sel = groups["switchf", t]
            assert set(sel) == {k for k in old if k[0] == next(iter(sel))[0]}
            for k in sorted(sel):
                row = dict(ds=k[0], size=k[1], rank=k[2], q=a.catalog[k]["q"], t=t)
                for (v, threads), o in groups.items():
                    if threads == t:
                        for metric in ["ms", "search", "init", "write"]:
                            row[v + "_" + metric] = a.ms(o, k, metric)
                for f in ["paired_samples", "trained", "fallbacks", "alternate"]:
                    row[f] = a.ms(sel, k, f)
                yield row


if __name__ == "__main__":
    files = ["rtaz", "rtls", "rtoldaz", "rtoldls", "rtmargin", "rtmarginaz", "rtmarginls"]
    a.save(
        out / "policies.csv",
        (r for name in files if (data / (name + ".csv")).exists() for r in policy(data / (name + ".csv"))),
    )
    a.save(out / "previous.csv", previous())
    if (data / "main.csv").exists():
        g = validate(data / "main.csv")
        a.save(out / "phases.csv", phases(g))
        a.save(out / "selection.csv", counters(g))
    for name in ["rep", "rtlong", "rtadverse"]:
        file = data / (name + ".csv")
        if file.exists():
            validate(file)
    print(len(answers), "distinct files with consistent completed results,", len(hashes), "executables")
