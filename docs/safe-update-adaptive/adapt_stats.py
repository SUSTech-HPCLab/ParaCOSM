"""Compare successful full-stream executions, retaining timeout counts."""

from collections import defaultdict
from pathlib import Path
import csv, sys, statistics as st


def read(file):
    with open(file, newline="") as source:
        yield from csv.DictReader(source)


def save(file, rows):
    rows = list(rows)
    with open(file, "w") as f:
        w = csv.DictWriter(f, list(dict.fromkeys(k for r in rows for k in r)), lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: round(v, 7) if isinstance(v, float) else v for k, v in row.items()})


def key(r):
    return r["ds"], int(r["size"]), int(r["rank"])


fields = "input edges applied changed pos neg final".split()
timing = "ms search init write span_ms pipeline tail".split()
catalog = {key(r): r for r in read("catalog.csv")}
applied = {key(r): int(r["expected_applied"]) for r in read("eligibility.csv")}
audit = {r["ds"]: r for r in read("audit.csv")}


def load_all(file, answers=None):
    if answers is None:
        answers = {}
    g = defaultdict(lambda: defaultdict(dict))
    for r in read(file):
        k = key(r)
        assert catalog[k]["q"] == r["q"] and r["valid"] == catalog[k]["valid"], k
        assert r["status"] in ("ok", "timeout"), (k, r["binary"], r["status"])
        assert (
            r["input"] == audit[k[0]]["updates"] and r["mode"] == "safe_parallel" and r["limit"] == "0"
        ), r
        a = g[(r["binary"], int(r["t"]))][k]
        assert r["rep"] not in a
        a[r["rep"]] = r
        if r["status"] == "timeout":
            continue
        z = tuple(int(r[f]) for f in fields)
        n, e, u, c, p, b, final = z
        assert (
            n == e
            and u == applied[k] == int(r["jobs"])
            and 0 <= c <= u <= n
            and c <= p <= c * 4294967295
            and b == 0
        )
        assert int(audit[k[0]]["base"]) + u == final
        assert answers.setdefault(k, z) == z, (r["binary"], k, answers[k], z)
    return g


def mean(a):
    return st.mean(a)


def ms(g, k, field="ms"):
    v = list(g[k].values())
    if not all(r["status"] == "ok" for r in v):
        return
    return mean([float(r.get(field) or 0) for r in v])


def summary(g, base="candidatef", active=True):
    for b, t in sorted(g):
        a = g[base, t]
        z = g[b, t]
        assert a.keys() == z.keys() and all(a[k].keys() == z[k].keys() for k in a)
        for ds in sorted({k[0] for k in a}):
            for n in [0, 6, 7, 8, 9, 10]:
                keys = [k for k in a if k[0] == ds and (applied[k] or not active) and (not n or k[1] == n)]
                if not keys:
                    continue
                x = {k for k in keys if ms(a, k)}
                y = {k for k in keys if ms(z, k)}
                common = sorted(x & y)
                out = dict(
                    ds=ds,
                    binary=b,
                    t=t,
                    size=n or "all",
                    files=len(keys),
                    both=len(common),
                    base_only=len(x - y),
                    new_only=len(y - x),
                    timeout=len(set(keys) - x - y),
                )
                if common:
                    old = [ms(a, k) for k in common]
                    new = [ms(z, k) for k in common]
                    out.update(
                        base_ms=sum(old),
                        ms=sum(new),
                        ratio=sum(old) / sum(new),
                        median=st.median(x / y for x, y in zip(old, new)),
                        wins=sum(x > y for x, y in zip(old, new)),
                        regress=sum(y > x * 1.2 and y > x + 10 for x, y in zip(old, new)),
                    )
                    for metric in ["search", "init", "write", "alternate"]:
                        out["base_" + metric] = sum(ms(a, k, metric) for k in common)
                        out[metric] = sum(ms(z, k, metric) for k in common)
                yield out


if __name__ == "__main__":
    answers = {}
    for file in sys.argv[1:]:
        print(file)
        g = load_all(file, answers)
        rows = list(summary(g, base="candidatef" if any(b == "candidatef" for b, t in g) else "fusef"))
        save(Path(file).stem + "_summary.csv", rows)
        for r in rows:
            if r["size"] == "all":
                print(*(round(v, 3) if isinstance(v, float) else v for v in r.values()))
