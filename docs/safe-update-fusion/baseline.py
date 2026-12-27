"""Check a fresh repeat of the previous binary and compare both reference runs."""

from pathlib import Path
import json
import statistics as st
import re
from summarize import read, write, check_log, total, num, geos, win, focus, replicated


def collect():
    raw = []
    medians = []
    for x in read("comparison"):
        m = dict(id=x["id"], path=x["path"], node=x["node"])
        for t in (16, 32):
            samples = []
            for i in range(1, 4):
                p = Path("baseline") / f"old-{x['id']}-{t}-{i}.json"
                a = json.loads(p.read_text())
                assert a["rc"] == 0 and a["ok"] and a["exe"] == "old"
                assert a["path"] == x["path"] and a["threads"] == t and a["trial"] == i
                assert str(a["node"]) == x["node"] and str(a["q"]) == x["id"]
                assert a["domains"] == t // 16 and 0 < a["writers"] <= t
                for field in ["positive", "negative", "unsafe", "applied"]:
                    assert int(x[field]) == a[field]
                log = p.with_suffix(".log")
                for field, value in check_log(log, x, t).items():
                    assert value == a[field], (p, field, value, a[field])
                a["wall_s"], a["rss_kib"] = map(float, p.with_suffix(".wall").read_text().split())
                a["replica_bytes"] = int(re.search(r"replica_bytes=(\d+)", log.read_text())[1])
                a["overlap"] = max(0, min(a["end_ms"], a["search"]) - a["begin_ms"])
                raw.append(a)
                samples.append(a)
            for field in [
                "ms",
                "init",
                "search",
                "write",
                "span_ms",
                "pipeline",
                "overlap",
                "wall_s",
                "tail",
                "head_loads",
                "advances",
                "shared",
                "stolen",
                "nested",
            ]:
                m[field + str(t)] = st.median(r[field] for r in samples)
        medians.append(m)
    assert len(raw) == 774 == len(list(Path("baseline").glob("*.json")))
    write("baseline_trials", raw)
    write("baseline_medians", medians)
    print("PASS 774 fresh baseline runs, identical binding and counts")


def compare():
    fresh = {r["path"]: r for r in read("baseline_medians")}
    xs = read("distinct100")
    for x in xs:
        for k, v in fresh[x["path"]].items():
            if k not in ("node", "path", "id"):
                x["repeat_" + k] = v
    groups = {
        "fixed100": xs,
        "focus": [r for r in xs if r["path"][3:] in focus],
        "other": [r for r in xs if r["path"][3:] not in focus],
        "indexed": [r for r in xs if r["path"][3:] in replicated()],
        "unindexed": [r for r in xs if r["path"][3:] not in replicated()],
        "short28": [r for r in xs if int(r["short28"])],
    }
    for node in [0, 2, 4, 6]:
        groups["node" + str(node)] = [r for r in xs if int(r["node"]) == node]
    out = []
    for name, rs in groups.items():
        for k in ["ms", "init", "search", "span_ms", "write", "pipeline", "wall_s"]:
            item = dict(group=name, n=len(rs), stage=k)
            for prefix, title in [("old_", "history"), ("repeat_", "baseline"), ("", "new")]:
                a, b = [prefix + k + t for t in ("16", "32")]
                x, y = total(rs, a), total(rs, b)
                item[title + "16"] = x
                item[title + "32"] = y
                item[title + "_ratio"] = x / y
                item[title + "_geo"] = geos(rs, a, b)
            for t in ("16", "32"):
                item["change" + t] = 100 * (item["new" + t] / item["baseline" + t] - 1)
                item["wins" + t] = win(rs, k + t, "repeat_" + k + t)
            item["better_scale"] = sum(
                num(r, k + "16") / num(r, k + "32")
                > num(r, "repeat_" + k + "16") / num(r, "repeat_" + k + "32")
                for r in rs
            )
            out.append(item)
            if name in ["fixed100", "focus"] and k in ["search", "ms", "init", "span_ms", "write"]:
                print(
                    name,
                    k,
                    *[
                        round(item[i], 4)
                        for i in ("change16", "change32", "history_ratio", "baseline_ratio", "new_ratio")
                    ],
                )
    write("matched_stages", out)
    write("matched100", xs)


if __name__ == "__main__":
    collect()
    compare()
