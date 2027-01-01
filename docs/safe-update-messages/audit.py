"""Audit every attempt and regenerate the paired tables without graph data."""

from collections import Counter, defaultdict
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
from statistics import median

from run import HERE, ENGINES, LIMIT, MANIFEST, read

DS = dict(AZ="Amazon", LJ="LiveJournal", LS="LSBench", OK="Orkut-R")
NAMES = dict(tf="TurboFlux", sb="SymBi", ns="NewSP", cg="CaLiG")
TEAMS = (16, 32)


def save(path, rows):
    with path.open("w", newline="") as f:
        fields = dict.fromkeys(k for row in rows for k in row)
        w = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def key(r):
    return r["ds"], int(r["rank"])


def config(r):
    return key(r), r["algorithm"], int(r["threads"])


def by_id(rows):
    result = {config(r): r for r in rows}
    assert len(result) == len(rows) == 3200
    return result


def ok(r):
    return r["status"] == "OK"


def ratio(x, y):
    return round(x / y, 6) if y else ""


def audit(out, raw):
    files = {key(r): r for r in read(MANIFEST / "catalog.csv") if r["size"] == "8"}
    applied = {
        key(r): int(r["expected_applied"]) for r in read(MANIFEST / "eligibility.csv") if r["size"] == "8"
    }
    graph = {r["ds"]: r for r in read(MANIFEST / "audit.csv")}
    old = by_id(read(HERE / "before.csv"))
    if raw:
        results = []
        for p in sorted(raw.glob("*.json")):
            r = json.loads(p.read_text())
            r["cpus"] = ",".join(map(str, r["cpus"]))
            if "error" in r:
                r["error"] = " ".join(r["error"].split())
            results.append(r)
    else:
        results = read(out / "trials.csv")
    data = by_id(results)
    assert Counter(k[0] for k in files) == {d: 100 for d in DS}
    assert set(data) == set(old) == set(itertools.product(files, ENGINES, TEAMS))
    assert len({r["binary"] for r in results}) == 1
    assert {r["binary"] for r in old.values()} == {
        "6af08e37305d8fc014a70f0497641401852c4ec4374c4c3f2c1afd916709140c"
    }
    proofs = [r for r in read(HERE.parent / "safe-update-blocks/static.csv") if r["size"] == "8"]
    formerly = {k for (k, a, t), r in old.items() if r["status"] == "TIMEOUT"}
    new = read(out / "endpoints.csv")
    assert {key(r) for r in new} == formerly
    proof = {key(r): int(r["delta"]) for r in proofs + new}
    for r in proofs + new:
        assert files[key(r)]["q"] == r["q"] and int(r["final"]) - int(r["initial"]) == int(r["delta"])
    counts = defaultdict(set)
    for ident, r in data.items():
        k, a, t = ident
        prev = old[ident]
        assert all(r[f] == v for f, v in files[k].items())
        assert prev["sha256"] == r["sha256"] and prev["q"] == r["q"]
        for m in (prev, r):
            assert m["mode"] == "safe_parallel" and m["layout"] == "cost"
            assert int(m["cap"]) == LIMIT and int(m["limit"]) == 0
            assert int(m["input"]) == int(graph[k[0]]["updates"])
        cpus = list(map(int, r["cpus"].split(",")))
        assert len({x // 2 for x in cpus}) == len(cpus) == t and all(0 <= x < 384 for x in cpus)
        assert list(map(int, data[k, a, 16]["cpus"].split(","))) == cpus[:16]
        if r["valid"] == "disconnected":
            assert r["status"] == prev["status"] == "UNSUPPORTED" and "disconnected query" in r["error"]
            assert not r.get("ms") and int(r["rc"]) == -6
            continue
        if r["status"] == "TIMEOUT":
            assert int(r["rc"]) == -14 and not r.get("ms") and float(r["wall"]) >= 1799
            continue
        assert ok(r) and int(r["rc"]) == 0 and 0 < float(r["ms"]) <= LIMIT * 1000
        assert r["kernel"] == "empty" or r["columns"] == "cost"
        assert int(r["input"]) == int(r["edges"])
        assert int(r["jobs"]) == int(r["applied"]) == applied[k]
        assert int(r["final"]) == int(graph[k[0]]["base"]) + applied[k]
        assert int(r["neg"]) == 0 and 0 <= int(r["changed"]) <= applied[k]
        assert not int(r.get("wraps") or 0) and not int(r.get("at_cap") or 0)
        count = int(r["pos"])
        large = int(r.get("wide_updates") or 0)
        counts[k].add((count, int(r["changed"]), large))
        if k in proof:
            assert count == proof[k], (ident, count, proof[k])
        if ok(prev):
            assert r["changed"] == prev["changed"] and large == int(prev["at_cap"] or 0)
            if not large:
                assert count == int(prev["pos"]) + (int(prev["wraps"] or 0) << 64), ident
            else:
                assert k in proof and count >= int(prev["pos"]) + (int(prev["wraps"]) << 64)
    assert all(len(s) == 1 for s in counts.values())
    # These were run outside the timing matrix with graph verification
    # and per-insertion trace output enabled.
    traces = read(out / "traces.csv")
    wanted = formerly | {key(r) for r in old.values() if int(r["wraps"] or 0)}
    assert len(traces) == 2 * len(wanted)
    assert {(key(r), int(r["threads"])) for r in traces} == set(itertools.product(wanted, TEAMS))
    archived = {
        (key(r), int(r["threads"])): r
        for r in read(HERE.parent / "safe-update-blocks/uncapped.csv")
        if r["size"] == "8"
    }
    for k in wanted:
        pair = [r for r in traces if key(r) == k]
        assert len({(r["trace_sha256"], r["raw_sha256"]) for r in pair}) == 1
        for r in pair:
            t = int(r["threads"])
            run = data[k, "tf", t]
            assert all(str(run[f]) == r[f] for f in ("binary", "q", "kernel", "applied", "changed", "pos"))
            if (k, t) in archived:
                assert r["raw_sha256"] == archived[k, t]["raw_sha256"]
    print(len(traces), "full trace checks")
    prefix = read(out / "prefixes.csv")
    intervals = {(k, int(graph[k[0]]["updates"]) * j // 4) for k in formerly for j in range(1, 4)}
    assert {(key(r), int(r["prefix"])) for r in prefix} == intervals and len(prefix) == len(intervals)
    for r in prefix:
        k = key(r)
        source = next(s for s in traces if key(s) == k)
        origin = next(s for s in new if key(s) == k)
        assert (r["q"], r["initial"], r["trace_sha256"]) == (
            source["q"],
            origin["initial"],
            source["trace_sha256"],
        )
        assert int(r["static"]) - int(r["initial"]) == int(r["incremental"]) <= proof[k]
    print(len(prefix), "interior prefix checks")
    print(
        Counter(r["status"] for r in results),
        len(counts),
        "files with consistent answers,",
        len(set(counts) & set(proof)),
        "independent static differences checked",
    )
    if raw:
        save(out / "trials.csv", results)
    order = sorted(files, key=lambda k: (k[0], int(files[k]["q"][2:]), k[1]))
    pairs = []
    table = []
    for k in order:
        f = files[k]
        cat = f["valid"] if f["valid"] != "ok" else ("active" if applied[k] else "empty")
        info = dict(
            dataset=DS[k[0]],
            q=f["q"],
            kind=f["kind"],
            rank=k[1],
            category=cat,
            applied=applied.get(k, ""),
            path=f["path"],
        )
        row = dict(info)
        for a in ENGINES:
            p = dict(info, algorithm=NAMES[a])
            for t in TEAMS:
                r = data[k, a, t]
                prev = old[k, a, t]
                p[f"previous_{t}"] = prev["status"]
                p[f"previous_ms_{t}"] = prev["ms"]
                p[f"status_{t}"] = r["status"]
                for col in (
                    "ms",
                    "search",
                    "init",
                    "write",
                    "wall",
                    "kernel",
                    "active",
                    "rss_kb",
                    "other_est_s",
                    "smt_s",
                ):
                    p[f"{col}_{t}"] = r.get(col, "") if ok(r) else ""
                row[f"{NAMES[a]}_{t}_ms"] = r["ms"] if ok(r) else r["status"]
            p["speedup"] = row[f"{NAMES[a]}_speedup"] = (
                ratio(float(p["ms_16"]), float(p["ms_32"])) if p["ms_16"] and p["ms_32"] else ""
            )
            pairs.append(p)
        if counts[k]:
            row["pos"], row["changed"], row["wide_updates"] = next(iter(counts[k]))
        table.append(row)
    save(out / "times_8v.csv", table)
    save(out / "paired.csv", pairs)
    save(
        out / "timeouts.csv",
        [
            p
            for p in pairs
            if "TIMEOUT" in (p["previous_16"], p["previous_32"], p["status_16"], p["status_32"])
        ],
    )
    save(out / "large.csv", [r for r in table if r.get("pos", 0) >= 2**64])
    stats = []
    for ds in [*DS.values(), "all"]:
        for a in [*NAMES.values(), "all"]:
            matched = [
                p
                for p in pairs
                if p["speedup"] and ds in (p["dataset"], "all") and a in (p["algorithm"], "all")
            ]
            for name, subset in [
                ("all", matched),
                ("common", [p for p in matched if p["previous_ms_16"] and p["previous_ms_32"]]),
                (
                    "recovered",
                    [p for p in matched if p["previous_16"] == "TIMEOUT" and p["previous_32"] == "TIMEOUT"],
                ),
                *(
                    (kind, [p for p in matched if p["category"] == kind])
                    for kind in ("active", "empty", "non_simple")
                ),
            ]:
                if not subset:
                    continue
                s = dict(
                    dataset=ds,
                    algorithm=a,
                    subset=name,
                    pairs=len(subset),
                    wins32=sum(float(p["ms_16"]) > float(p["ms_32"]) for p in subset),
                    median_ratio=median(float(p["speedup"]) for p in subset),
                )
                for field in ("ms", "search", "init", "write", "wall", "previous_ms"):
                    if field == "previous_ms" and name != "common":
                        continue
                    for t in TEAMS:
                        col = f"{field}_{t}"
                        totals = sorted(float(p[col]) for p in subset)
                        s[col] = round(math.fsum(totals), 6)
                        if field == "ms":
                            s[f"median_{t}"] = median(totals)
                            s[f"p95_{t}"] = totals[math.ceil(0.95 * len(totals)) - 1]
                        if field == "previous_ms":
                            s[f"old_over_new_{t}"] = ratio(s[col], s[f"ms_{t}"])
                    s[field + "_ratio"] = ratio(s[field + "_16"], s[field + "_32"])
                stats.append(s)
    save(out / "scaling.csv", stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("out", type=Path)
    parser.add_argument("--raw", type=Path)
    args = parser.parse_args()
    audit(args.out, args.raw)
