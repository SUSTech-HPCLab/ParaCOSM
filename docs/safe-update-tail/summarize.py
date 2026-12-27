"""Reduction and checks on the fixed samples, side runs and diagnostics."""

import csv
import re
import statistics as st
from pathlib import Path

from control import focus, lanes, replicated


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
    assert len(groups["focus"]) == 4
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
    data = {r["path"][3:]: r for r in read("distinct100")}
    copies = set(replicated())
    primary = sum(lanes, [])
    detailed = []
    core = []
    benefit = []
    for q in primary + sorted(copies - set(primary)):
        for t in (16, 32):
            row = dict(query=q, threads=t, replicated=int(q in copies))
            for exe in ("old", "oldtail", "new", "nocopy") if q in primary else ("new", "nocopy"):
                runs = []
                for trial in range(1, 4):
                    f = Path("controls") / f"{q.replace('/', '')}-{t}-{trial}-{exe}.log"
                    a = check_log(f, data[q], t)
                    assert a["domains"] == t // 16 and a["remote_borrows"] == a["remote_candidates"] == 0
                    m = re.search(r"replica_bytes=(\d+)", f.read_text())
                    expected = (
                        (t // 16) * 1613576 if row["replicated"] and exe in ("oldtail", "new") else 0
                    )
                    assert int(m[1] if m else 0) == expected
                    detailed.append(
                        dict(query=q, threads=t, trial=trial, exe=exe, replica_bytes=expected, **a)
                    )
                    runs.append(a)
                for k in a:
                    row[exe + "_" + k] = st.median(x[k] for x in runs)
            if q in primary:
                core.append(row)
            if row["replicated"]:
                benefit.append({k: v for k, v in row.items() if not k.startswith("old")})
    assert len(detailed) == len(Path("control.log").read_text().splitlines())
    write("control_trials", detailed)
    write("control_medians", core)
    write("replicas", [x for x in benefit if x["threads"] == 32])
    write("single", [x for x in benefit if x["threads"] == 16])
    benefit = [x for x in benefit if x["threads"] == 32]
    print("PASS", len(detailed), "control runs", len(benefit), "replicated queries")
    for key in ["init", "search", "ms", "span_ms"]:
        print(
            key, "nocopy vs new", *[round(total(benefit, k + "_" + key), 3) for k in ["nocopy", "new"]]
        )
    for t in [16, 32]:
        for x in core:
            if x["threads"] == t and x["query"] in focus:
                print(
                    x["query"],
                    t,
                    *[round(x[k + "_search"], 2) for k in ["old", "oldtail", "nocopy", "new"]],
                )
    return copies


def touch(copies):
    data = {r["path"][3:]: r for r in read("distinct100")}
    records = []
    for q in sorted(copies):
        f = Path("placement") / (q.replace("/", "") + ".log")
        check_log(f, data[q], 32)
        raw = [
            list(map(int, line.split()[1:]))
            for line in f.read_text().splitlines()
            if line.startswith("READ ")
        ]
        assert len(raw) == 32 and {x[0] for x in raw} == set(range(32)) and len({x[1] for x in raw}) == 2
        keys = ["lookups", "resolved", "sampled", "local", "unknown"]
        a = dict(zip(keys, map(sum, zip(*(x[2:] for x in raw)))))
        assert 0 <= a["resolved"] <= a["lookups"] and a["local"] + a["unknown"] <= a["sampled"]
        records.append(dict(query=q, **a))
    write("placement", records)
    print("lookups, resolved, sampled, local, unknown", *[int(total(records, k)) for k in keys])


def tail():
    data = {r["path"][3:]: r for r in read("distinct100")}
    details = []
    result = []
    for q in sum(lanes, []):
        if q not in focus:
            continue
        for t in [16, 32]:
            for folder, tag in [("samples", "base"), ("after", "safe_updates")]:
                f = Path(folder) / (q.replace("/", "") + f"-{t}-diag_{tag}.log")
                a = check_log(f, data[q], t)
                fins = []
                for line in f.read_text().splitlines():
                    if not line.startswith("FIN "):
                        continue
                    _, tid, finish, jobs, loads = line.split()
                    details.append(
                        dict(
                            query=q,
                            threads=t,
                            exe=tag,
                            worker=tid,
                            finish=finish,
                            jobs=jobs,
                            head_loads=loads,
                        )
                    )
                    fins.append(float(finish))
                assert len(fins) == t and abs(max(fins) - a["search"]) < 0.01
                mid = st.median(fins)
                result.append(
                    dict(
                        query=q,
                        threads=t,
                        exe=tag,
                        first=min(fins),
                        median=mid,
                        last=max(fins),
                        gap=max(fins) - mid,
                        shared=a["shared"],
                        nested=a["nested"],
                    )
                )
    write("tails", result)
    write("workers", details)
    for x in result:
        if x["threads"] == 32:
            print(x["query"], x["exe"], round(x["gap"], 2))


if __name__ == "__main__":
    stages()
    tail()
    touch(controls())
