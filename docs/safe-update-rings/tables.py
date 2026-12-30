"""Render matched timing and completion tables and audit the two external count checks."""
import argparse
from collections import defaultdict
from itertools import product
from pathlib import Path
from statistics import median

from sweep import HERE, ENGINES, TEAMS, key, read
from summarize import compare, ok, write

NAMES = dict(AZ="Amazon", LJ="LiveJournal", LS="LSBench", OK="Orkut-R")
ENG = dict(tf="TurboFlux", sb="SymBi", ns="NewSP", cg="CaLiG")
PLANS = ("separator", "quotient", "cyclic_quotient")
OLD = list(product(["ref"], ENGINES[:2], TEAMS))
NEW = list(product(["work"], ENGINES, TEAMS))


def check(dest, rows):
    expected = {(key(r), t, a): dict(r, algorithm=a)
                for r in read(HERE.parent / "safe-update-index/real-trace.csv")
                if r["algorithm"] == "tf" for t in [r["threads"]] for a in ENGINES}
    for r in read(dest / "trace.csv"):
        assert expected.pop((key(r), r["threads"], r["algorithm"])) == r
    assert not expected
    cases = {key(r): r for r in rows if r["ds"] == "LS" and r["variant"] == "work"
             and r["status"] == "OK" and r["kernel"] in PLANS}
    capped = {}
    exact = bounds = 0
    for item in read(dest / "static.csv"):
        r = cases.pop(key(item))
        assert (item["kernel"], item["q"]) == (r["kernel"], r["q"])
        delta = int(item["final"]) - int(item["initial"])
        value = int(r["pos"]) + (int(r["wraps"]) << 64)
        assert (int(item["delta"]), int(item["reported"]), item["at_cap"]) == (delta, value, r["at_cap"])
        if int(r["at_cap"]):
            assert delta >= value
            bounds += 1
            capped[key(item)] = item
        else:
            assert delta == value
            exact += 1
    assert not cases, sorted(cases)
    if capped:
        extra = read(dest / "uncapped.csv")
        assert len({r["binary"] for r in extra}) == 1
        assert len(extra) == 2 * len(capped)
        assert {(key(r), r["threads"]) for r in extra} == set(product(capped, TEAMS))
        for k, ref in capped.items():
            pair = [r for r in extra if key(r) == k]
            assert len({r["raw_sha256"] for r in pair}) == 1
            for r in pair:
                assert r["full"] == ref["delta"] and r["bounded"] == ref["reported"]
                assert r["cap_hits"] == ref["at_cap"] and r["q"] == ref["q"]
    print("independent checks", exact, "exact,", bounds, "at cap")


def cell(x):
    return f"{float(x):.3f}×" if x != "" else "—"


def render(dest):
    trials = read(dest / "trials.csv")
    check(dest, trials)
    all_groups = defaultdict(dict)
    for r in trials:
        all_groups[key(r)][r["variant"], r["algorithm"], r["threads"]] = r
    scaling = {(r["ds"], r["size"], r["algorithm"]): r for r in read(dest / "scaling.csv")
               if r["variant"] == "work" and r["split"] == "all"}
    text = ["# 完整插入流的结果", "",
            "扩展比为 16 线程累计增量耗时除以 32 线程累计增量耗时。只比较两档都完成的文件与算法配对。"
            "比值大于 1 表示 32 线程更快。不同算法的共同完成集可能不同。", ""]

    def row(*items):
        text.append("| " + " | ".join(str(x) for x in items) + " |")

    def table(*cols):
        row(*cols)
        row(*["---"] * len(cols))

    table("图", "配对数", "32 更快", "16 线程总秒数", "32 线程总秒数", "累计耗时比", "耗时比中位数")
    for ds in NAMES:
        pairs = [(g["work", a, "16"], g["work", a, "32"]) for k, g in all_groups.items()
                 for a in ENGINES if k[0] == ds and ok(g, *product(["work"], [a], TEAMS))]
        cmp = compare(pairs)
        row(NAMES[ds], len(pairs), cmp["faster"], round(cmp["ms_a"] / 1000, 3),
            round(cmp["ms_b"] / 1000, 3), cell(cmp["ms_ratio"]), cell(cmp["ms_median"]))
    text.extend(["", "## 各算法与查询规模", "", "每格是累计时间的扩展比，括号内为两档共同完成的文件数。", ""])
    table("图", "顶点数", "文件数", *ENG.values())
    for ds in NAMES:
        for size in [*map(str, range(6, 11)), "all"]:
            values = [scaling[ds, size, a] for a in ENGINES]
            row(NAMES[ds], size, values[0]["total"],
                *(f"{cell(v['ms_ratio'])} ({v['paired']})" for v in values))
    text.extend(["", "## 完成覆盖率", "",
                 "各列是文件数。旧版 4 组覆盖 TurboFlux 和 SymBi，新版 8 组增加 NewSP 和 CaLiG。"
                 "新增和丢失均以两版共有的 4 组为准，按至少一组完成判断。", ""])
    table("图", "总数", "旧版全过", "新版原 4 组全过", "新版 8 组全过", "旧版全超时", "新版 8 组全超时", "新增", "丢失")
    for ds in NAMES:
        gs = [g for k, g in all_groups.items() if k[0] == ds]
        def solved(configs, every=False):
            return {i for i, g in enumerate(gs) if (all if every else any)(ok(g, c) for c in configs)}
        old, new = solved(OLD), solved(NEW[:4])
        row(NAMES[ds], len(gs), len(solved(OLD, True)), len(solved(NEW[:4], True)), len(solved(NEW, True)),
            len(gs) - len(old), len(gs) - len(solved(NEW)), len(new - old), len(old - new))
    text.extend(["", "## 与旧版比较", "",
                 "每个算法要求两版在 16 和 32 线程下都完成。耗时比为旧版除以新版。"
                 "恢复和丢失按对应线程的全部文件计算。", ""])
    table("图", "算法", "线程", "配对数", "恢复", "丢失", "增量", "初始化", "搜索", "写图", "增量比中位数")
    for r in read(dest / "matched.csv"):
        if r["ds"] in NAMES and r["split"] == r["size"] == "all":
            row(NAMES[r["ds"]], ENG[r["algorithm"]], r["threads"], r["paired"], r["recovered"], r["lost"],
                *(cell(r[f]) for f in ("ms_ratio", "init_ratio", "search_ratio", "write_ratio", "ms_median")))
    text.extend(["", "## 同一批输入上的扩展性", "",
                 "两个版本的分母保持一致。每个文件与算法的组合必须在两版、两档线程都完成。"
                 "表中为 16 线程累计时间除以 32 线程累计时间。"
                 "最后三行按新版两档都选用的 LSBench 内核分组。", ""])
    table("图或内核", "配对数", "旧版增量", "新版增量", "旧版搜索", "新版搜索", "旧版 32 更快", "新版 32 更快")
    for bucket in (*NAMES, *PLANS):
        before, after = [], []
        for k, g in all_groups.items():
            if k[0] != (bucket if bucket in NAMES else "LS"):
                continue
            for a in ENGINES[:2]:
                if not ok(g, *product(("ref", "work"), (a,), TEAMS)):
                    continue
                pair = tuple(g["work", a, t] for t in TEAMS)
                if bucket in PLANS and any(r["kernel"] != bucket for r in pair):
                    continue
                before.append(tuple(g["ref", a, t] for t in TEAMS))
                after.append(pair)
        ref, work = compare(before), compare(after)
        row(NAMES.get(bucket, bucket), len(before),
            *(cell(s[f]) for f in ("ms_ratio", "search_ratio") for s in (ref, work)),
            ref["faster"], work["faster"])
    text.extend(["", "## LSBench 内核", "",
                 "只比较两个线程数都完成且选用相同内核的查询。"
                 "多分区数表示至少一档在一个绑定或容斥项内使用多个回放分区。"
                 "新增指该算法旧版两档都超时。各阶段均为 16 线程累计耗时除以 32 线程累计耗时。", ""])
    table("算法", "内核", "配对数", "多分区数", "新增", "32 更快", "增量", "初始化", "搜索", "写图", "增量比中位数")
    summary = []
    for a, plan in product(ENGINES, (*PLANS, "dfs")):
        x, y = [("work", a, t) for t in TEAMS]
        gs = [g for k, g in all_groups.items() if k[0] == "LS" and ok(g, x, y)
              and g[x]["kernel"] == g[y]["kernel"] == plan]
        stats = compare([(g[x], g[y]) for g in gs])
        extra = sum(max(int(g[c]["slices"]) for c in (x, y)) > 1 for g in gs)
        gain = sum(not any(ok(g, ("ref", a, t)) for t in TEAMS) for g in gs) if a in ENGINES[:2] else ""
        row(ENG[a], plan, len(gs), extra, gain, stats["faster"],
            *(cell(stats[f]) for f in ("ms_ratio", "init_ratio", "search_ratio", "write_ratio", "ms_median")))
        summary.append(dict(algorithm=a, kernel=plan, partitioned=extra, recovered=gain, **stats))
    write(dest / "kernels.csv", summary)
    text.extend(["", "## 交替补测", "",
                 "每个文件每种设置做 3 次，只有两种设置全部完成才计算比值。"
                 "先取各设置的时间中位数再求和。LiveJournal 合并两种原有算法，LSBench 分区对照使用 TurboFlux。"
                 "最后两项使用四图各 5 个输入，对比同一适配器的 byte 和 cost 策略。", ""])
    table("旧设置 / 新设置", "线程", "完整配对 / 总数", "旧设置超时次数", "新设置超时次数", "增量比", "增量比中位数")
    paired = read(dest / "paired.csv")
    policies = read(dest / "controls.csv")
    for name, subset, prefix, times in [
            ("LiveJournal 旧版 / 新版", [r for r in paired if r["ds"] == "LJ"],
             ("baseline_ok", "work_ok"), ("ms_a", "ms_b")),
            *((p + " 单分区 / 自适应分区", [r for r in paired if r["kernel"] == p],
               ("baseline_ok", "work_ok"), ("ms_a", "ms_b")) for p in PLANS),
            *((ENG[a] + " byte / cost", [r for r in policies if r["algorithm"] == a],
               ("byte_ok", "cost_ok"), ("byte_ms", "cost_ms")) for a in ENGINES[2:])]:
        for t in TEAMS:
            group = [r for r in subset if r["threads"] == t]
            pairs = [(float(r[times[0]]), float(r[times[1]])) for r in group if all(r[f] for f in times)]
            row(name, t, f"{len(pairs)} / {len(group)}", *(sum(3 - int(r[f]) for r in group) for f in prefix),
                cell(sum(a for a, _ in pairs) / sum(b for _, b in pairs)) if pairs else "—",
                cell(median(a / b for a, b in pairs)) if pairs else "—")
    text.extend(["", "## 扩大商图分区对照范围", "",
                 "选择 TurboFlux 两档完成且 32 线程使用多个回放分区的所有商图文件。"
                 "同一文件的每种设置运行 3 次。表中给出完成所有重复的配对数。"
                 "按文件取耗时中位数再相加，比值大于 1 表示右侧设置更快。"
                 "常规预算上限只影响普通任务，保留高扇出任务额外切分和全部工作线程。", ""])
    table("左侧 / 右侧", "内核", "线程", "完整配对 / 总数", "右侧更快", "增量比", "搜索比", "增量比中位数")
    for name, file, teams, fields in (
            ("单分区 / 自适应分区", "quotient-control", TEAMS, ("ms_a", "ms_b", "search_a", "search_b")),
            ("自适应分区 / 常规预算上限 16", "granularity", ("32",),
             ("work_ms", "coarse_ms", "work_search", "coarse_search"))):
        records = read(dest / (file + ".csv"))
        for plan, t in product(PLANS[1:], teams):
            group = [r for r in records if r["kernel"] == plan and r.get("threads", "32") == t]
            done = [r for r in group if r["ms_ratio"]]
            totals = [sum(float(r[f]) for r in done) for f in fields]
            row(name, plan, t, f"{len(done)} / {len(group)}",
                sum(float(r["ms_ratio"]) > 1 for r in done),
                cell(totals[0] / totals[1]) if totals[1] else "—",
                cell(totals[2] / totals[3]) if totals[3] else "—",
                cell(median(float(r["ms_ratio"]) for r in done)) if done else "—")
    text.extend(["", "## 新增超时复测", "",
                 "原线程数与节点不变。6 秒复测和 24 秒诊断各自独立。时间列只包含完成的样本。"
                 "24 秒诊断还比较新版强制 bits 策略。", ""])
    table("图", "顶点数", "查询", "算法", "线程", "时限", "版本", "完成", "增量中位数 ms", "最大等待中位数 ms")
    for filename in ("recheck.csv", "tail-check.csv"):
        by_setting = defaultdict(list)
        for r in read(dest / filename):
            by_setting[key(r), r["algorithm"], r["threads"], r["variant"]].append(r)
        for (k, a, t, v), group in sorted(by_setting.items()):
            done = [r for r in group if r["status"] == "OK"]
            row(NAMES[k[0]], k[1], group[0]["q"], ENG[a], t, group[0]["cap"], v, f"{len(done)} / {len(group)}",
                *(round(median(float(r[f]) for r in done), 2) if done else "—" for f in ("ms", "lag_ms")))
    text.extend(["", "## 搜索尾部的双因素诊断", "",
                 "独立测试构建保留原代价模型，其余因素各有两种取值。"
                 "每组 8 次，24 秒时限。耗时及最大等待均以毫秒为单位，统计完成的运行。", ""])
    table("顺序选择", "回放任务粒度", "完成", "增量中位数", "最短", "最长", "搜索中位数", "最大等待中位数")
    factors = read(dest / "tail-factors.csv")
    for mode in ("cost", "layout", "paired", "both"):
        rows = [r for r in factors if r["variant"] == mode]
        passed = [r for r in rows if r["status"] == "OK"]
        times = [float(r["ms"]) for r in passed]
        row("配对" if mode in ("paired", "both") else "交替", 8 if mode in ("layout", "both") else 2,
            f"{len(passed)} / {len(rows)}",
            *(round(f(times), 2) if times else "—" for f in (median, min, max)),
            *(round(median(float(r[f]) for r in passed), 2) if passed else "—" for f in ("search", "lag_ms")))
    (dest / "TABLES.md").write_text("\n".join(text) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("dest", type=Path)
    render(parser.parse_args().dest)
