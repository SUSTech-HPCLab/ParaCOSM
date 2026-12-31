"""Render all tables directly from the checked CSVs."""
import argparse
from itertools import product
from pathlib import Path
from analyze import DATASETS, ENGINES, TEAMS, SOURCES, read

GRAPHS = dict(AZ="Amazon", LJ="LiveJournal", LS="LSBench", OK="Orkut-R", all="合计")
ENG = dict(tf="TurboFlux", sb="SymBi", ns="NewSP", cg="CaLiG", all="合计")


def render(dest):
    def index(name, cols):
        rows = read(dest / (name + ".csv"))
        idx = {tuple(r[c] for c in cols.split()): r for r in rows}
        assert len(rows) == len(idx)
        return idx

    lines = []

    def table(fields, rows):
        lines.append("| " + " | ".join(fields) + " |")
        lines.append("| --- |" + " ---: |" * (len(fields) - 1))
        for values in rows:
            assert len(values) == len(fields)
            lines.append("| " + " | ".join(map(str, values)) + " |")
        lines.append("")

    def speed(row, col="ms_ratio"):
        return f"{float(row[col]):.3f}×" if row[col] else "—"

    def ms(row, col):
        return f"{float(row[col])/1000:.3f}"

    prefix = "ds size algorithm "
    coverage = index("coverage", prefix + "variant threads")
    matched = index("matched", prefix + "threads")
    scaling = index("scaling", prefix + "variant cohort")
    actions = index("decisions", "ds algorithm threads")
    controls = index("controls", "ds threads group")
    repeated = index("repeat", "ds algorithm threads")
    slices = index("slices", "threads group")
    orders = index("orders", "size rank algorithm")

    def summarize(k, name):
        def ok(t):
            return " → ".join(coverage[k + (v, t)]["ok"] for v in SOURCES)
        a, b = [matched[k + (t,)] for t in TEAMS]
        old, new = [scaling[k + (v, "common")] for v in SOURCES]
        both = scaling[k + ("work", "within")]
        assert a["paired"] == b["paired"] == old["paired"] == new["paired"]
        return [name, a["total"], ok("16"), ok("32"), a["paired"], speed(a), speed(b),
                speed(old), speed(new), f'{both["faster"]}/{both["paired"]}', speed(both)]

    cols = ["组别", "总数", "16 完成", "32 完成", "共同配对", "16 版本比", "32 版本比",
            "旧扩展", "新扩展", "新版 32 更快", "新版全可比扩展"]
    lines.extend(["# 版本变化与线程扩展", "",
                  "[主报告](README.md) · [方法](METHOD.md) · [复现](REPRODUCE.md)", "",
                  "单位为文件与算法配对。完成数按旧 → 新列出。共同配对要求两版两档都完成。"
                  "版本比为旧版累计增量时间除以新版，扩展比为 16 线程累计时间除以 32 线程。"
                  "最后两列单独统计新版两档都完成的全部配对，包含新增完成的项。", "",
                  "## 按图和查询规模", ""])
    groups = [(d, s, "all") for d in DATASETS for s in ("6", "7", "8", "9", "10", "all")]
    groups.append(("all", "all", "all"))
    table(cols, [summarize(k, GRAPHS[k[0]] + (" " + k[1] + "v" if k[1] != "all" else ""))
                 for k in groups])
    lines.extend(["## 按算法", "", "旧版 NewSP、CaLiG 使用历史记录，另见下方本轮四算法交替复测。", ""])
    table(cols, [summarize((d, "all", a), GRAPHS[d] + " " + ENG[a])
                 for d, a in product(GRAPHS, ENGINES)])

    lines.extend(["## 32 线程的耗时分解", "",
                  "只看共同配对。两列增量时间以秒计。其余比值均为旧版除以新版。"
                  "墙钟含装载。搜索与写图可以重叠。逐项增量中位数对每项赋相同权重。", ""])
    rows = []
    for d, s, a in groups:
        r = matched[d, s, a, "32"]
        name = GRAPHS[d] + (" " + s + "v" if s != "all" else "")
        rows.append([name, r["paired"], ms(r, "ms_a"), ms(r, "ms_b"),
                     *[speed(r, c) for c in ("init_ratio", "search_ratio", "write_ratio",
                                            "ms_ratio", "ms_median", "wall_ratio")]])
    table(["图", "配对", "旧增量", "新增量", "初始化", "搜索", "写图", "增量", "增量中位数", "墙钟"], rows)

    lines.extend(["## 32 线程在完整输入上的策略使用", "",
                  "各列为完成记录中触发相应路径的个数，可能重叠。回退列统计至少一次回退的记录。"
                  "单段不排除不同绑定和不同项间的并行。", ""])
    fields = ["ok", "paired_samples_cases", "alternate_cases", "fallbacks_cases", "label_pairs_cases",
              "merged_terms_cases", "rerooted_cases", "lifted_cases", "slices_cases"]
    table(["图和算法", "完成", "配对采样", "选备选", "回退", "标签对", "合并项", "静态换根", "动态边际", "多段"],
          [[GRAPHS[d] + " " + ENG[a], *(actions[d, a, "32"][c] for c in fields)]
           for d, a in product(GRAPHS, ENGINES)])
    lines.extend(["## 敏感性检查", "",
                  "按列分别给出累计增量比。各列使用各自共同完成的集合。漂移列为同一旧版程序在上轮与本轮的比值。"
                  "去重列保留原始顶点编号。详见 [controls.csv](controls.csv)。", ""])
    table(["图", "线程", "主对照", "本轮 TF/SB", "上轮四算法基线", "去重", "历史 test", "同程序漂移"],
          [[GRAPHS[d], t, speed(matched[d, "all", "all", t]),
            *(speed(controls[d, t, name]) for name in ("fresh", "history", "unique", "test_split", "drift"))]
           for d, t in product(GRAPHS, TEAMS)])
    lines.extend(["## 三轮交替复测", "",
                  "20 组各取两个历史成本分位点，四算法两档各三轮。先取单项中位数，"
                  "只纳入所有轮次都完成的配对。样本不含上轮超时的输入。", ""])
    table(["图和算法", "共同配对", "16 增量", "32 增量", "16 搜索", "32 搜索"],
          [[GRAPHS[d] + " " + ENG[a], repeated[d, a, "16"]["paired"],
            *(speed(repeated[d, a, t], c) for c, t in product(("ms_ratio", "search_ratio"), TEAMS))]
           for d, a in product(GRAPHS, ENG) if d == "all" or a == "all"])

    lines.extend(["## 机制对照", "",
                  "同一源码仅切换一项。采用备用物理核，绑定与主测不同。"
                  "对每个文件和算法先取三轮中位数。森林为跳过边际判断除以启用判断，"
                  "顺序为交替试跑除以同前缀有预算试跑。", ""])
    def control(label, r):
        return [label, r["paired"], r["faster"], speed(r), speed(r, "search_ratio"),
                speed(r, "ms_median"), speed(r, "wall_ratio")]
    rows = [control(f"森林 {t} 线程", slices[t, "file_median"]) for t in TEAMS]
    for (s, rank, a), r in orders.items():
        if a == "all":
            title = f'{s}v {r["q"]}' if rank != "all" else "合计"
            rows.append(control("顺序 32 线程 " + title, r))
    table(["对照", "配对", "新版更快", "增量", "搜索", "增量中位数", "墙钟"], rows)
    lines.extend(["## 新增超时", "",
                  "逐项在备用物理核交替复测，每版五轮，24 秒上限。"
                  "时间以秒计，五轮均完成才给中位数。主测状态保持不变。", ""])
    table(["输入", "算法", "线程", "旧版低于 6 秒", "新版低于 6 秒", "旧中位数", "新中位数"],
          [[f'{GRAPHS[r["ds"]]} {r["size"]}v {r["q"]}', ENG[r["algorithm"]], r["threads"],
            r["ref_under6s"], r["work_under6s"],
            *(ms(r, c) if r[c] else "—" for c in ("ref_ms", "work_ms"))]
           for r in read(dest / "losses.csv")])
    (dest / "TABLES.md").write_text("\n".join(lines))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("dest", type=Path)
    render(p.parse_args().dest)
