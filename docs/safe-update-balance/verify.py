"""Cross-check the frozen release evidence in addition to rerunning the table scripts."""

from collections import defaultdict
from pathlib import Path

from results import HERE, STUDY, active, answer, catalog, key, ok, read


def check(folder: Path):
    artifacts = {}
    for line in (folder / "binaries.sha256").read_text().splitlines():
        digest, artifact = line.split()
        artifacts[artifact] = digest
    counts = defaultdict(set)
    by_layout = defaultdict(set)
    selection = {
        "trials": {"byte": "baseline", "auto": "release"},
        "rings": {"before": "baseline", "first": "release", "cycle": "cycle"},
        "ablation": dict.fromkeys(("auto", "bits", "byte", "skip"), "ablate"),
        "repeats": {"before": "baseline", "auto": "release", "byte": "release", "bits": "release"},
        "boundary": {"byte": "baseline", "auto": "cycle"},
    }
    for file, sources in selection.items():
        for r in read(folder / (file + ".csv")):
            assert artifacts[sources[r.get("variant", r["layout"])]] == r["binary"], (file, r)
            if not ok(r):
                continue
            k = key(r)
            assert int(r["applied"]) == active[k]
            counts[k].add(answer(r) + (int(r["wraps"] or 0), int(r["at_cap"] or 0)))
            assert len(counts[k]) == 1, (k, counts[k])
            if file == "trials":
                by_layout[r["layout"]].add(k)

    previous = [r for r in read(STUDY / "real-trace.csv") if r["algorithm"] in ("tf", "sb")]
    assert previous == read(folder / "prefixes.csv")
    proved = set()
    for r in read(folder / "exact.csv"):
        if ok(r):
            k = key(r)
            _, pos, neg, wraps, cap = next(iter(counts[k]))
            assert cap == neg == 0 and int(r["pos"]) == pos and int(r["wraps"]) == wraps
            assert int(r["delta"]) == int(r["final"]) - int(r["initial"]) == pos + (wraps << 64)
            proved.add(k)
    for r in read(folder / "confirmed.csv"):
        assert r["byte"] == r["auto"] and len(r["byte"]) == 64
        proved.add(key(r))
    assert by_layout["auto"] - by_layout["byte"] <= proved

    traces = read(folder / "ring-traces.csv")
    assert {key(r) for r in traces} == {
        key(r) for r in read(folder / "rings.csv") if r["cohort"] == "unicyclic"
    }
    unresolved = set()
    for r in traces:
        k = key(r)
        if "TIMEOUT" in (r["byte"], r["auto"]):
            unresolved.add(k)
            continue
        assert r["byte"] == r["auto"] and len(r["byte"]) == 64 and int(r["applied"]) == active[k]
        if k in counts:
            assert answer(r) + (int(r["wraps"]), int(r["at_cap"])) in counts[k]
    prefixes = defaultdict(dict)
    for name in ("unresolved.csv", "long-prefix.csv"):
        for r in read(folder / name):
            k = key(r)
            assert k in unresolved and catalog[k]["q"] == r["q"]
            if ok(r):
                fields = tuple(r[f] for f in ("applied", "changed", "pos", "final", "sha256"))
                row = prefixes[k, r["limit"]]
                assert row.setdefault(r["layout"], fields) == fields
    assert {k for k, _ in prefixes} == unresolved
    assert all(set(g) == {"byte", "auto"} and g["byte"] == g["auto"] for g in prefixes.values())
    print(
        "Matched all completed counts across builds.",
        len(proved),
        "static or trace checks,",
        len(unresolved),
        "prefix only.",
    )


if __name__ == "__main__":
    check(HERE)
