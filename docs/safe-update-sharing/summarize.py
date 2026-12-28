"""Reduction and checks on the fixed samples, side runs and diagnostics."""

import csv
import re
import statistics as st
from pathlib import Path

from compare import lanes, schedule, indexed, primary

focus = ["8v/Q_31", "8v/Q_19", "8v/Q_20"]


def replicated():
    return ["8v/Q_" + str(q) for q in indexed]


def read(name):
    with open(name + ".csv") as f:
        return list(csv.DictReader(f))


def write(name, rows):
    with open(name + ".csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


def num(r, k):
    return float(r[k])


def total(rows, k):
    return sum(num(r, k) for r in rows)


def win(rows, k, l):
    return sum(num(r, k) < num(r, l) for r in rows)


def geos(rows, k, l):
    return st.geometric_mean(num(r, k) / num(r, l) for r in rows)


def stages():
    a = read("distinct100")
    groups = {
        "fixed100": a,
        "8v": read("complete8v"),
        "rest": [r for r in a if r["path"][3:] not in focus],
        "indexed": [r for r in a if r["path"][3:] in replicated()],
        "unindexed": [r for r in a if r["path"][3:] not in replicated()],
        "short28": [r for r in a if int(r["short28"])],
        "focus": [r for r in a if r["path"][3:] in focus],
        "multi_no_leaf": [r for r in a if r["shape"] == "multi" and int(r["min_degree"]) >= 2],
    }
    out = []
    for group, rs in groups.items():
        for k in ["ms", "init", "search", "span_ms", "write", "pipeline", "tail", "wall_s"]:
            d = {"group": group, "n": len(rs), "stage": k}
            for pre in ["old_", ""]:
                x, y = pre + k + "16", pre + k + "32"
                d[pre + "sum16"] = total(rs, x)
                d[pre + "sum32"] = total(rs, y)
                d[pre + "scale"] = total(rs, x) / total(rs, y)
                d[pre + "geo"] = geos(rs, x, y)
                d[pre + "wins"] = win(rs, y, x)
            for t in ["16", "32"]:
                x, y = "old_" + k + t, k + t
                d["gain" + t] = total(rs, x) / total(rs, y)
                d["faster" + t] = win(rs, y, x)
                d["geo_gain" + t] = geos(rs, x, y)
            out.append(d)
    write("stages", out)
    write("focus", [x for x in groups["focus"]])
    assert len(groups["focus"]) == 3
    for r in read("trials"):
        assert int(r["domains"]) == int(r["threads"]) // 16
        assert int(r["remote_candidates"]) == int(r["remote_borrows"]) == 0
        assert int(r["remote_loads"]) <= int(r["head_loads"])
        assert 0 <= int(r["shared"]) <= int(r["splits"]) and int(r["shared"]) <= int(r["stolen"])
        assert 0 <= int(r["relayed"]) <= int(r["nested"]) <= int(r["shared"])
        assert int(r["nested"]) <= int(r["nested_candidates"]) <= int(r["stolen"])
        assert (int(r["nested"]) > 0) == (int(r["max_level"]) > 1)
    copies = set(replicated())
    for r in read("trials"):
        if r["path"] in {x["path"] for x in a}:
            assert int(r["replica_bytes"]) == (
                int(r["threads"]) // 16 * 1613576 if r["path"][3:] in copies else 0
            )
    return groups


def check_log(path, q, t):
    s = path.read_text()
    parts = dict(re.findall(r"(\w+)=([\w.+-]+)", s))
    assert "244341 edge updates." in s
    for field, title in [
        ("positive", "positive matches"),
        ("negative", "negative matches"),
        ("unsafe", "unsafe updates"),
    ]:
        assert re.search(r"(\d+) " + title, s)[1] == q[field], path
    assert parts["jobs"] == parts["applied"] == q["applied"] and int(parts["active"]) == t
    a = {k: float(parts[k]) for k in ["init", "search", "write", "span_ms", "pipeline", "tail"]}
    a["ms"] = float(re.search(r"Incremental Matching: ([\d.]+)ms", s)[1])
    for k in [
        "head_loads", "advances", "writers",
        "splits",
        "shared",
        "stolen",
        "nested",
        "nested_candidates",
        "relayed",
        "max_level",
        "domains",
        "remote_loads",
        "remote_borrows",
        "remote_candidates",
    ]:
        a[k] = int(parts.get(k, 0))
    assert 0 <= a["shared"] <= a["splits"] and a["shared"] <= a["stolen"]
    return a


def controls():
    ref = {int(x["id"]): x for x in read("distinct100")}
    raw = []
    detail = []
    diag = []
    workers = []
    for i in range(4):
        for q, t, r, exe in schedule(i):
            path = Path("controls") / f"{q}-{t}-{r}-{exe}.log"
            assert int(ref[q]["node"]) == i * 2
            a = check_log(path, ref[q], t)
            assert a["domains"] == t // 16 and not a["remote_candidates"] and not a["remote_borrows"]
            text = path.read_text()
            b = int(re.search(r"replica_bytes=(\d+)", text)[1])
            assert b == (1613576 * (t // 16) if q in indexed else 0)
            record = dict(query="8v/Q_" + str(q), threads=t, trial=r, exe=exe, replica_bytes=b, **a)
            if exe.startswith("diag_"):
                reversed_chunks = exit_seeds = 0
                fins = []
                bins = [0] * 8
                jobs = 0
                ids = set()
                for line in text.splitlines():
                    if not line.startswith("FIN "):
                        continue
                    _, tid, fin, n, *hist = line.split()
                    assert len(hist) == 10
                    rev, exits = map(int, hist[8:])
                    hist = hist[:8]
                    reversed_chunks += rev
                    exit_seeds += exits
                    ids.add(int(tid))
                    jobs += int(n)
                    fins.append(float(fin))
                    bins = [x + int(y) for x, y in zip(bins, hist)]
                    workers.append(
                        dict(
                            query=record["query"],
                            trial=r,
                            exe=exe,
                            tid=tid,
                            finish=fin,
                            jobs=n, reverse_chunks=rev, exit_loads=exits,
                            **{"batch" + str(j + 1): c for j, c in enumerate(hist)},
                        )
                    )
                assert ids == set(range(t)) and jobs == int(ref[q]["applied"])
                assert len(fins) == t and abs(max(fins) - a["search"]) < 0.01
                record.update(
                    reverse_chunks=reversed_chunks, exit_loads=exit_seeds,
                    median=st.median(fins),
                    last=max(fins),
                    gap=max(fins) - st.median(fins),
                    claims=sum(bins),
                    branches=sum((j + 1) * v for j, v in enumerate(bins)),
                )
                record.update({"batch" + str(i + 1): v for i, v in enumerate(bins)})
                diag.append(record)
            else:
                raw.append(record)
    assert len(raw) + len(diag) == len(Path("control.log").read_text().splitlines()) == 256
    assert len(diag) == 64 and len(workers) == 2048
    write("control_trials", raw)
    write("workers", workers)
    write("diagnostics", diag)
    for q in primary:
        for t in [16, 32]:
            query = "8v/Q_" + str(q)
            row = dict(query=query, threads=t)
            for exe in ("old", "new", "fixed", "separate"):
                group = [x for x in raw if x["threads"] == t and x["query"] == query and x["exe"] == exe]
                assert len(group) == 3
                for k in a:
                    row[exe + "_" + k] = st.median(x[k] for x in group) if group else ""
            detail.append(row)
    write("control_medians", detail)
    summaries = []
    for q in primary:
        name = "8v/Q_" + str(q)
        row = dict(query=name)
        for tag in ["old", "new"]:
            group = [x for x in diag if x["query"] == name and x["exe"] == "diag_" + tag]
            assert len(group) == 4
            for k in ["median", "last", "gap", "shared", "stolen", "nested", "max_level"]:
                row[tag + "_" + k] = st.median(x[k] for x in group)
            for k in ["claims", "branches"] + ["batch" + str(x) for x in range(1, 9)]:
                row[tag + "_" + k] = sum(x[k] for x in group)
        summaries.append(row)
    write("tails", summaries)
    for t in [16, 32]:
        for option, field in [
            ("old", "search"),
            ("fixed", "search"),
            ("fixed", "advances"),
            ("separate", "search"),
            ("separate", "ms"), ("separate", "write"),
        ]:
            group = [x for x in detail if x["threads"] == t and x[option + "_" + field] != ""]
            old = total(group, option + "_" + field)
            current = total(group, "new_" + field)
            print(
                t,
                len(group),
                option,
                field,
                round(old, 2),
                round(current, 2),
                round(100 * (current / old - 1), 2),
            )
    print("PASS", len(raw), "timed control runs and", len(diag), "diagnostics")


if __name__ == "__main__":
    stages()
    controls()
