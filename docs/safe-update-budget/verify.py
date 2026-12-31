"""Require one independent decomposition check per file and exact prefix coverage."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

from analyze import ENGINES, TEAMS, RINGS, audit, key, read


def verify(dest, history=RINGS, configurations=None, extra_traces=()):
    if configurations is None:
        configurations = (
            ("trials", dict(ref="before", work="release")),
            ("repeat-trials", dict(ref="before", work="release")),
            ("slice-trials", dict(manual="manual", automatic="automatic")),
            ("order-trials", dict(alternating="alternating", automatic="automatic")),
        )
    hashes = {f: digest for digest, f in (line.split() for line in
              (dest / "binaries.sha256").read_text().splitlines())}
    for name, labels in configurations:
        rows = read(dest / (name + ".csv"))
        assert {r["variant"] for r in rows} == set(labels)
        for r in rows:
            assert r["binary"] == hashes[labels[r["variant"]]]
    data = audit(read(dest / "trials.csv"), False)
    wanted = defaultdict(set)
    answers = {}
    checked = {}
    for k, group in data.items():
        for (v, a, t), r in group.items():
            if v == "work" and r["status"] == "OK":
                answers[k] = r
                if r["kernel"] in ("separator", "cyclic_quotient", "quotient"):
                    wanted[k].add(r["kernel"])
    for table in ("static", "labels"):
        for row in read(dest / (table + ".csv")):
            k = key(row)
            assert (table == "static") == (k[0] == "LS")
            assert k not in checked and k in wanted and row["kernel"] in wanted[k]
            checked[k] = row
            r = answers[k]
            assert row["q"] == r["q"]
            assert int(row["final"]) - int(row["initial"]) == int(row["delta"])
            assert int(row["reported"]) == int(r["pos"]) + (int(r["wraps"]) << 64)
            assert int(row.get("at_cap", 0)) == int(r["at_cap"])
            if int(r["at_cap"]):
                assert int(row["delta"]) >= int(row["reported"])
            else:
                assert int(row["delta"]) == int(row["reported"])
    assert set(checked) == set(wanted), set(wanted) ^ set(checked)
    print("endpoint coverage", Counter((k[0], r["kernel"]) for k, r in checked.items()))

    previous = {key(r) for r in read(history / "trials.csv")
                if r["variant"] == "work" and r["status"] == "OK"}
    gained = answers.keys() - previous
    assert gained <= checked.keys(), gained - checked.keys()
    print("newly answered files with independent endpoints", len(gained))

    capped = {k for k, r in answers.items() if int(r["at_cap"])}
    traced = capped.union(extra_traces)
    raw = {}
    for r in read(dest / "uncapped.csv"):
        k, t = key(r), r["threads"]
        assert (k, t) not in raw and k in traced
        assert r["binary"] == hashes["uncapped"] and len(r["raw_sha256"]) == 64
        assert r["full"] == checked[k]["delta"] and r["bounded"] == checked[k]["reported"]
        assert r["cap_hits"] == answers[k]["at_cap"] and r["changed"] == answers[k]["changed"]
        raw[k, t] = r["raw_sha256"]
    assert set(raw) == set(product(traced, TEAMS))
    assert all(raw[k, "16"] == raw[k, "32"] for k in traced)
    print("saturated files", len(capped), "files traced", len(traced), "traces", len(raw))

    baseline = read(RINGS.parent / "safe-update-index/real-trace.csv")
    expected = {(key(r), r["threads"], a): dict(r, algorithm=a)
                for r in baseline if r["algorithm"] == "tf" for a in ENGINES}
    rows = read(dest / "trace.csv")
    assert len(rows) == len(expected) == 160
    assert {(key(r), r["threads"], r["algorithm"]): r for r in rows} == expected
    print("ordered prefix checks", len(rows))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    verify(parser.parse_args().dest)
