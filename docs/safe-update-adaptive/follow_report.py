"""Validate independent follow-up runs against the primary counts and flag list."""

import argparse
from pathlib import Path
import os
import sys

here = Path(__file__).resolve().parent
p = argparse.ArgumentParser()
p.add_argument("--cross", type=Path, default=here.parent / "safe-update-cross")
p.add_argument("--data", type=Path, default=here)
p.add_argument("--out", type=Path, default=here)
args = p.parse_args()
data = args.data.resolve()
out = args.out.resolve()
out.mkdir(exist_ok=True, parents=True)
cross = args.cross.resolve()
sys.path.insert(0, str(cross))
os.chdir(cross)
import adapt_stats as a
import summarize as s
import regressions as reg

answers = {}
a.load_all(data / "main.csv", answers)
flags = list(s.read(out / "regressions.csv"))
adverse = {s.key(r) for r in flags}
previous = {s.key(r) for r in s.read("regressions.csv")}
hashes = {}
for file in ["adaptive.sha256", "follow.sha256", "recalibrate.sha256"]:
    if not (data / file).exists():
        continue
    for row in (data / file).read_text().splitlines():
        digest, b = row.split()
        hashes[b] = digest


def collect(name, keys, versions, threads, cap, reps):
    path = data / (name + ".csv")
    if not path.is_file():
        return
    runs = a.load_all(path, answers)
    assert set(runs) == {(b, t) for b in versions.split() for t in threads}, (name, set(runs))
    lanes = {}
    for (b, t), g in runs.items():
        assert set(g) == keys, (name, b, t, len(g), len(keys))
        for k, records in g.items():
            assert set(records) == set(map(str, range(reps)))
            for r in records.values():
                assert r["exe"] == hashes[b] and int(r["cap"]) == cap
                assert lanes.setdefault(k, r["node"]) == r["node"]
    print(name, len(keys), "files", len(runs) * reps * len(keys), "verified attempts")
    if name == "rtadverse":
        measurements = [
            dict(r, binary={"goldf": "reff", "switchf": "candidatef"}[r["binary"]]) for r in a.read(path)
        ]
        pairs = list(s.collapse(measurements, range(reps), cap))
        s.save(out / "adverse_pairs.csv", pairs)
        by = {s.key(r): r for r in pairs}
        confirmations = []
        for flag in flags:
            r = by[s.key(flag)]
            first, second, tag = next(x for x in reg.comparisons if x[2] == flag["contrast"])
            x, y = r.get(first + "_ms"), r.get(second + "_ms")
            decision = (
                "lost_completion"
                if x and not y
                else "incomplete"
                if not (x and y)
                else "slower"
                if y > 1.2 * x and y > x + 10
                else "not_flagged"
            )
            confirmations.append(
                dict(
                    ds=r["ds"],
                    size=r["size"],
                    q=r["q"],
                    rank=r["rank"],
                    contrast=tag,
                    initial=flag["reason"],
                    confirmation=decision,
                    first_done=r[first + "_done"],
                    second_done=r[second + "_done"],
                    first_ms=x,
                    second_ms=y,
                )
            )
        s.save(out / "confirmations.csv", confirmations)
    for result in a.summary(runs, base="switchf"):
        yield dict(run=name, **result)


def all_results():
    def valid(ds, n):
        return {k for k, v in a.catalog.items() if k[0] in ds and k[2] < n and v["valid"] != "disconnected"}

    def flagged(ds, old=False):
        return {k for k in (previous if old else adverse) if k[0] in ds}

    both = [16, 32]
    yield from collect("rtrecheck", flagged(["AZ"]), "switchf interleavef relaxf widerf", [32], 20, 1)
    yield from collect(
        "rttransfer",
        {k for k in valid(["AZ", "LJ", "LS", "OK"], 14) if k[2] >= 10},
        "switchf interleavef",
        both,
        6,
        1,
    )
    yield from collect("rtconfirm32", valid(["AZ"], 100), "switchf interleavef widerf", [32], 6, 1)
    yield from collect("rtnarrow", valid(["AZ"], 100), "switchf interleavef relaxf widerf", [16], 6, 1)
    yield from collect("rtrebalance", valid(["AZ"], 100), "switchf interleavef relaxf widerf", [32], 6, 1)
    yield from collect("rtadverse", adverse, "switchf goldf", both, 6, 3)
    yield from collect(
        "rtoutlier", flagged(["AZ"]), "switchf goldf priorf otherf rescuef strongf", [32], 20, 1
    )
    yield from collect("rtlongflags", flagged(["LJ", "OK"]), "switchf goldf dispatchf", [32], 20, 2)
    yield from collect("rtrescue", valid(["AZ"], 100), "switchf goldf rescuef strongf", both, 6, 1)
    yield from collect(
        "rtmargin", flagged(["AZ"], True), "switchf priorf mutef marginf strictf", [32], 10, 3
    )
    yield from collect("rtmarginaz", valid(["AZ"], 10), "switchf priorf mutef marginf strictf", [32], 10, 2)
    yield from collect("rtmarginls", flagged(["LS"], True), "switchf mutef marginf strictf", [32], 25, 2)
    yield from collect("rtdispatch", valid(["LJ", "OK"], 30), "switchf dispatchf goldf", [32], 6, 1)


s.save(out / "follow_summary.csv", all_results())

if (data / "recheck_trace.csv").exists():
    traces = list(s.read(data / "recheck_trace.csv"))
    by = {}
    for row in traces:
        k = s.key(row)
        assert row["status"] in ("ok", "timeout")
        if row["status"] == "ok":
            assert int(row["pos"]) == answers[k][4] and int(row["applied"]) == a.applied[k]
            assert row["sha256"] == by.setdefault(k, row["sha256"])
    print(len(traces), "trace attempts", sum(r["status"] == "ok" for r in traces), "matched")
