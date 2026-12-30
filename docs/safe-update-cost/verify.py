"""Check the archived primary and supplemental trials without a graph cache."""

from collections import defaultdict

from analyze import HERE, PREVIOUS, audit, key, ok, read, sample
import bounded
import factorial
import repeat


def main():
    digests = {r.split()[1]: r.split()[0] for r in (HERE / "binaries.sha256").read_text().splitlines()}
    raw = read(HERE / "trials.csv")
    groups = audit(raw, partial=False)
    assert all(r["binary"] == digests["before" if r["layout"] == "auto" else "release"] for r in raw)
    assert len([k for k in groups if sample(k) == "evaluation"]) == 1427

    reference = read(PREVIOUS.parent / "safe-update-index" / "real-trace.csv")
    expected = [r for r in reference if r["algorithm"] in ("sb", "tf")]
    assert read(HERE / "prefixes.csv") == expected and len(expected) == 80
    exact = {key(r): r for r in read(HERE / "static.csv")}
    checked = defaultdict(int)
    for r in raw:
        if (ok(r) and r["ds"] == "LS" and r["valid"] == "ok" and r["kernel"] in ("separator", "quotient")
                and int(r["at_cap"]) == 0):
            s = exact[key(r)]
            assert int(s["final"]) - int(s["initial"]) == int(s["delta"])
            assert int(s["delta"]) == int(r["pos"]) + (int(r["wraps"]) << 64)
            checked[key(r)] += 1
    assert checked and set(checked) == set(exact) and len(exact) == 60
    limits = read(HERE / "limits.csv")
    entries = {key(r): r for r in limits}
    assert len(entries) == len(limits)
    expected = set()
    for r in raw:
        if (r["ds"] != "LS" or r["layout"] != "cost" or r["threads"] != "32" or
                sample(key(r)) != "evaluation"):
            continue
        if ok(r) and not int(r["at_cap"]):
            continue
        expected.add(key(r))
        s = entries[key(r)]
        assert r["q"] == s["q"]
        if ok(r):
            assert s["status"] == "capped" and key(r) not in exact
            assert int(s["reported"]) == int(r["pos"]) + (int(r["wraps"]) << 64)
            assert int(s["final"]) - int(s["initial"]) == int(s["delta"]) >= int(s["reported"])
        else:
            assert s["status"] == "timeout" and not s["delta"]
    assert expected == set(entries)
    print("static", len(checked), "files", sum(checked.values()), "runs")
    repeats = read(HERE / "repeat.csv")
    repeat.check(repeats, groups, repeat.choose(groups), 3, 12, HERE)
    budget = read(HERE / "bounded.csv")
    assert all(r["binary"] == digests["bounded"] for r in budget)
    bounded.check(budget, groups, HERE)
    training = read(HERE / "calibration.csv")
    assert all(r["binary"] == digests["calibration"] for r in training)
    bounded.check(training, groups, HERE, calibration=True)
    cases = read(HERE / "factorial.csv")
    assert all(r["binary"] == digests["factorial"] for r in cases)
    assert len(repeats) == 288 and len(cases) == 1248
    factorial.check(cases, groups, 3, HERE)
    print("Verified", len(repeats), "repeats,", len(cases), "factorial trials,",
          len(budget) + len(training), "order calibration trials")


if __name__ == "__main__":
    main()
