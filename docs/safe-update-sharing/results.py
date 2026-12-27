from stats import *


def read(name):
    return list(csv.DictReader(open("previous/" + name + ".csv")))


old = {r["path"]: r for name in ["complete8v", "distinct100"] for r in read(name)}
assert len(old) == 129
for row in rows:
    past = old[row["path"]]
    for k in ["positive", "negative", "applied", "unsafe"]:
        if row[k] is not None:
            assert int(past[k]) == row[k], (row["path"], k)
    for k in [
        "ms16",
        "ms32",
        "init16",
        "init32",
        "search16",
        "search32",
        "write16",
        "write32",
        "wall_s16",
        "wall_s32",
        "speedup",
        "advances16",
        "advances32",
        "head_loads16",
        "head_loads32",
        "pipeline16",
        "pipeline32",
        "tail16",
        "tail32",
        "span_ms16",
        "span_ms32",
        "overlap16",
        "overlap32",
    ]:
        row["old_" + k] = float(past[k])
    row["old_runs"] = int(past["runs16"])
    for t in ["16", "32"]:
        row["gain" + t] = row["old_ms" + t] / row["ms" + t] if row["ms" + t] else None
        row["init_gain" + t] = row["old_init" + t] / row["init" + t] if row["init" + t] else None
if "--final" in sys.argv:
    assert len(trials) == 774 and not fail and all(r["paired"] for r in rows)
    assert len({(r["q"], r["threads"], r["trial"]) for r in trials}) == 774
    assert all(x["wall_s"] > 0 for x in trials)
    assert {r["path"] for r in distinct} == {r["path"] for r in read("distinct100")}
mixed = [r for r in rows[:128] if r["id"] == r["representative"]]
assert len(mixed) == 100 and {r["path"] for r in mixed} == {
    r["path"] for r in read("complete_unique100")
}
degrees = {r["path"]: r["min_degree"] for r in csv.DictReader(open("degrees.csv"))}
badpaths = {r["path"] for r in read("previous_slow8")}
bad = [r for r in distinct if r["path"] in badpaths]
for r in rows:
    r["min_degree"] = int(degrees[r["path"]])
    r["focus8"] = int(r["path"] in badpaths)
    r["short28"] = int(old[r["path"]]["short28"] == "1")
    for t in ["16", "32"]:
        r["search_gain" + t] = r["old_search" + t] / r["search" + t] if r["search" + t] else None
assert len(bad) == 8
write_table("comparison", rows)
write_table("complete8v", main)
write_table("distinct100", distinct)
write_table("complete_unique100", mixed)
write_table("previous_slow8", bad)


def total(a, k):
    return sum(r[k] for r in a)


def summary(group, a):
    times = lambda k: total(a, k)
    res = dict(
        group=group,
        n=len(a),
        wins32=sum(r["speedup"] > 1 for r in a),
        all3=sum(r["wins"] == 3 for r in a),
        pair_wins=sum(r["wins"] for r in a),
        geo=geo(r["speedup"] for r in a),
        median=med(r["speedup"] for r in a),
        sum_speedup=times("ms16") / times("ms32"),
        old_geo=geo(r["old_speedup"] for r in a),
        old_wins=sum(r["old_speedup"] > 1 for r in a),
        process_speedup=times("wall_s16") / times("wall_s32"),
    )
    for t in ["16", "32"]:
        res["gain_geo" + t] = geo(r["gain" + t] for r in a)
        res["gain_wins" + t] = sum(r["gain" + t] > 1 for r in a)
        res["search_gain_geo" + t] = geo(r["search_gain" + t] for r in a)
        res["search_wins" + t] = sum(r["search_gain" + t] > 1 for r in a)
        res["init_wins" + t] = sum(r["init_gain" + t] > 1 for r in a)
        res["init_gain_geo" + t] = geo(r["init_gain" + t] for r in a)
        for key in [
            "ms",
            "init",
            "search",
            "write",
            "span_ms",
            "overlap",
            "advances",
            "old_advances",
            "head_loads",
            "old_head_loads",
            "pipeline",
            "old_pipeline",
            "tail",
            "old_tail",
            "wall_s",
            "old_ms",
            "old_init",
            "old_search",
            "old_write",
            "old_span_ms",
            "old_overlap",
            "old_wall_s",
        ]:
            res[key + t + "_sum_s"] = times(key + t) / (1 if key.endswith("_s") else 1000)
            res[key + t + "_median"] = med(r[key + t] for r in a)
    return res


roll = []
for key, subset in [
    ("8v", main),
    ("8v-dedup", unique),
    ("distinct100", distinct),
    ("unique100", mixed),
    ("previous_slow8", bad),
    ("6v+7v", rows[100:]),
    ("old_under_100ms", [r for r in distinct if r["old_ms16"] < 100]),
    ("fixed_short28", [r for r in distinct if r["short28"]]),
    ("multi_no_leaf", [r for r in distinct if r["shape"] == "multi" and int(r["min_degree"]) >= 2]),
    ("8v_excluding_Q24", [r for r in main if r["id"] != "24"]),
]:
    a = [r for r in subset if r["paired"]]
    if not a:
        continue
    out = summary(key, a)
    roll.append(out)
    print(
        key,
        out["n"],
        out["wins32"],
        out["pair_wins"],
        *[
            round(out[k], 4)
            for k in [
                "geo",
                "median",
                "ms16_sum_s",
                "ms32_sum_s",
                "sum_speedup",
                "gain_geo16",
                "gain_geo32",
                "process_speedup",
            ]
        ],
    )
if roll:
    write_table("rollup", roll)
