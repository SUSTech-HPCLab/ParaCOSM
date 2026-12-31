"""Separate thread-count plan switches from within-plan scaling."""
from collections import Counter
from itertools import product
from pathlib import Path
import argparse

from study import analyze, read, write

PLAN = ("kernel", "strategy", "bindings", "terms", "eliminated", "triple_cores", "bridges")


def report(dest):
    data = analyze.audit(read(dest / "trials.csv"), False)
    details, summary = [], []
    for (ds, size, rank), g in sorted(data.items()):
        for engine in analyze.ENGINES:
            x, y = (g["work", engine, t] for t in analyze.TEAMS)
            if any(r["status"] != "OK" for r in (x, y)):
                continue
            shared = all(x[k] == y[k] for k in PLAN)
            blocked = any(int(r["eliminated"]) or int(r["triple_cores"]) for r in (x, y))
            group = "new" if blocked else "other"
            if not shared:
                group += "_switch"
            details.append((ds, size, engine, group, x, y))
    for ds, q, category in product(("AZ", "LJ", "LS", "OK", "all"), ("all", "9", "10"),
                                   ("new", "new_switch", "other", "other_switch", "all_new", "all")):
        pairs = [(x, y) for d, s, _, kind, x, y in details
                 if ds in ("all", d) and q in ("all", str(s)) and
                 (category in ("all", kind) or category == "all_new" and kind.startswith("new"))]
        if pairs:
            summary.append(dict(ds=ds, size=q, group=category, **analyze.compare(pairs)))
    write(dest / "cohorts.csv", summary)
    print("LS", Counter(kind for ds, _, _, kind, _, _ in details if ds == "LS"))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    report(p.parse_args().dest)
