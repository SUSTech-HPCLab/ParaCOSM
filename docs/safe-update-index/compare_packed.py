"""Independent crossover experiment. Both repetitions must finish for a timing pair."""

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--export", type=Path)
    parser.add_argument("--dest", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()
    report.catalog = {
        report.key(r): r for r in report.read(report.MANIFEST / "catalog.csv")
    }
    report.active = {
        report.key(r): int(r["expected_applied"])
        for r in report.read(report.MANIFEST / "eligibility.csv")
    }
    report.audit = {
        r["ds"]: (int(r["base"]), int(r["updates"]))
        for r in report.read(report.MANIFEST / "audit.csv")
    }
    data = defaultdict(dict)
    controls = {
        report.key(r): report.answer(r)
        for r in report.read(args.dest / "assessed.csv")
        if r["assessment"] == "OK"
    }
    for name in ("byte", "bits"):
        if args.export:
            report.export(args.export / name, args.dest / (name + ".csv"))
        rows = report.read(args.dest / (name + ".csv"))
        print(name, Counter(r["status"] for r in rows))
        for r in rows:
            q = report.key(r)
            if r["status"] == "OK":
                assert report.validate(r) == "OK", r
                assert report.answer(r) == controls.setdefault(q, report.answer(r)), r
            k = (q, r["algorithm"], int(r["threads"]))
            slot = name, int(r["rep"])
            assert slot not in data[k]
            data[k][slot] = r
    result = []
    assert len(data) == 320 and all(len(group) == 4 for group in data.values())
    for dataset in ("AZ", "LJ", "LS", "OK", "all"):
        for algorithm in ("tf", "sb"):
            for t in report.TEAMS:
                groups = [
                    g
                    for (q, a, threads), g in data.items()
                    if (dataset in ("all", q[0])) and a == algorithm and threads == t
                ]
                both = [
                    g for g in groups if all(r["status"] == "OK" for r in g.values())
                ]
                row = dict(
                    ds=dataset,
                    algorithm=algorithm,
                    threads=t,
                    attempted=len(groups),
                    pairs=len(both),
                )
                for name in ("byte", "bits"):
                    row[name + "_ok"] = sum(
                        g[name, rep]["status"] == "OK" for g in groups for rep in (0, 1)
                    )
                for field in ("dcs_ms", "init", "search", "ms"):

                    def total(group, name):
                        return sum(float(group[name, i][field]) for i in (0, 1))

                    old = [total(g, "byte") / 2 for g in both]
                    new = [total(g, "bits") / 2 for g in both]
                    row[field + "_faster"] = sum(x > y for x, y in zip(old, new))
                    row[field + "_byte"] = (
                        round(sum(old) / len(both), 5) if both else ""
                    )
                    row[field + "_bits"] = (
                        round(sum(new) / len(both), 5) if both else ""
                    )
                    row[field + "_ratio"] = (
                        round(sum(old) / sum(new), 5) if sum(new) else ""
                    )
                result.append(row)
    report.write(args.dest / "packed.csv", result)


if __name__ == "__main__":
    main()
