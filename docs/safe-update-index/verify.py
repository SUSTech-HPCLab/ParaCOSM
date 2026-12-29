"""Cross-check the archived measurement sets offline, after report.py."""

from collections import Counter, defaultdict
from itertools import product
from report import HERE, MANIFEST, ALGOS, TEAMS, read, key


def fields(r, names):
    return tuple(r[f] for f in names.split())


def main():
    hashes = {
        line.split()[1]: line.split()[0]
        for line in (HERE / "qualification/binaries.sha256").read_text().splitlines()
    }
    runs = {
        "before": "original",
        "bits": "packed",
        **{name: "frozen" for name in ("main", "after", "repeats", "byte")},
    }
    for name, binary in runs.items():
        assert {r["binary"] for r in read(HERE / (name + ".csv"))} == {hashes[binary]}
    primary = read(HERE / "assessed.csv")
    singletons = {key(r): r for r in primary if r["assessment"] == "UNVERIFIED"}
    confirmed = read(HERE / "confirm.csv")
    expected = set(product(singletons, ALGOS))
    assert len(confirmed) == len(expected)
    assert {(key(r), r["algorithm"]) for r in confirmed} == expected
    for r in confirmed:
        assert fields(r, "status cap threads") == ("OK", "60", "32")
        cols = "q applied changed pos neg final"
        assert fields(singletons[key(r)], cols) == fields(r, cols)
    bases = {r["ds"]: int(r["base"]) for r in read(MANIFEST / "audit.csv")}
    first = {}
    for r in read(MANIFEST / "eligibility.csv"):
        if int(r["expected_applied"]) and r["valid"] == "ok":
            k = key(r)
            first[k[:2]] = min(k, first.get(k[:2], k))
    assert len(first) == 20
    traces = defaultdict(set)
    for filename, algos in (("real-trace", ALGOS), ("native-trace", ("tf", "sb"))):
        records = read(HERE / (filename + ".csv"))
        expected = set(product(first.values(), algos, TEAMS))
        assert len(records) == len(expected)
        assert {
            (key(r), r["algorithm"], int(r["threads"])) for r in records
        } == expected
        for r in records:
            if r["status"] == "TIMEOUT":
                continue
            assert r["status"] == "OK"
            assert int(r["applied"]) + bases[r["ds"]] == int(r["final"])
            assert 0 <= int(r["changed"]) <= int(r["applied"]) <= 4096
            assert len(r["sha256"]) == 64
            traces[key(r)].add(fields(r, "q applied changed pos final sha256"))
        print(filename, Counter(r.get("comparison", r["status"]) for r in records))
    assert all(len(values) == 1 for values in traces.values())
    integrated = read(HERE / "integration.csv")
    slots = set(product(first.values(), ("tf", "sb"), TEAMS, ("byte", "bits")))
    assert len(integrated) == len(slots) == 160
    for r in integrated:
        slots.remove((key(r), r["algorithm"], int(r["threads"]), r["layout"]))
        assert r["status"] == "OK"
        assert fields(r, "q applied changed pos final sha256") in traces[key(r)]
    print("Integrated layout checks", len(integrated))
    print("Trace groups with a result", len(traces), "of", len(first))
    print("Confirmed singletons", len(singletons))
    assert all(r["assessment"] in {"TIMEOUT", "UNVERIFIED", "OK"} for r in primary)
    print("Verified trial identities and available answers")


if __name__ == "__main__":
    main()
