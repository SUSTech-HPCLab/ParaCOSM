"""Generate the measured Safe Update report. No timing constants in the reduction."""

from compare_weights import decompose
from summarize import *

a = read("distinct100")
s = {x["stage"]: x for x in read("stages") if x["group"] == "fixed100"}
old = {x["path"]: x for x in read("previous/distinct100")}
g = next(x for x in read("rollup") if x["group"] == "distinct100")
queries = [next(x for x in a if x["path"][3:] == name) for name in focus]
c = read("control_medians")
copies = read("replicas")
placements = read("placement")
trials = read("trials")
tails = read("tails")
out = []
p = out.append


def table(*args):
    p("\n| " + " | ".join(args) + " |")
    p("|:---|" + "---:|" * (len(args) - 1))


def row(*args):
    p("| " + " | ".join(map(str, args)) + " |")


def ratio(v):
    return f"{float(v):.3f}×"


def change(new, old):
    return f"{100 * (new / old - 1):+.2f}%"


def pair(x, y):
    return f"{float(x):.2f} → {float(y):.2f}"


def duration(r, k):
    return pair(r["old_" + k], r[k])


def scale(r, k):
    return (
        ratio(num(r, "old_" + k + "16") / num(r, "old_" + k + "32"))
        + " → "
        + ratio(num(r, k + "16") / num(r, k + "32"))
    )


p("# Safe Update 在 Amazon 上的 NUMA 本地索引与尾部调度")
p(
    "\n[交互图表](Amazon.html) · [固定 100 图](distinct100.csv) · [全部 8v](complete8v.csv) · [原始计时](trials.csv) · [分阶段数据](stages.csv) · [分项对照](control_trials.csv) · [逐更新校验](trace_hashes.csv)"
)
p(f"""
以 44e5dff 为基线，固定 100 图的 32 线程搜索总时间变化 **{change(num(s["search"], "sum32"), num(s["search"], "old_sum32"))}**，增量匹配变化 **{change(num(s["ms"], "sum32"), num(s["ms"], "old_sum32"))}**。32 线程在 {s["search"]["faster32"]} 张图的搜索和 {s["ms"]["faster32"]} 张图的增量匹配上快于上版。16 到 32 线程的搜索合计加速比由 {ratio(s["search"]["old_scale"])} 变为 {ratio(s["search"]["scale"])}，增量匹配由 {ratio(s["ms"]["old_scale"])} 变为 {ratio(s["ms"]["scale"])}。

四张重点查询中有 {win(queries, "search32", "old_search32")} 张的 32 线程搜索比上版快，四图合计变化 {change(total(queries, "search32"), total(queries, "old_search32"))}。固定 100 图的 32 线程初始化变化 {change(num(s["init"], "sum32"), num(s["init"], "old_sum32"))}，完整写图变化 {change(num(s["span_ms"], "sum32"), num(s["span_ms"], "old_sum32"))}。下表与第一轮探索结果分开统计。

## 重点查询
""")
table(
    "查询",
    "搜索 16T 上版 → 新版 ms",
    "搜索 32T 上版 → 新版 ms",
    "32T 变化",
    "搜索加速比 上版 → 新版",
    "增量新版 16T → 32T ms",
    "32T 有本地副本",
)
for r in queries:
    assert old[r["path"]]["sha256"] == r["sha256"]
    row(
        r["path"][3:],
        duration(r, "search16"),
        duration(r, "search32"),
        change(num(r, "search32"), num(r, "old_search32")),
        scale(r, "search"),
        pair(r["ms16"], r["ms32"]),
        "是" if any(z["query"] == r["path"][3:] for z in copies) else "否",
    )
p("""
Q_2 指上一轮回退清单中的 7v/Q_2。8v/Q_2 也包含在完整测试和分项对照里。图编号只用于实验选择，执行器仅使用图结构、标签及实际线程拓扑。
""")
p("### 重点查询的额外配对复测")
p(
    "\n主表的 Q_4 在 16 线程下波动较大。为四张重点图各加八轮同机复测，每轮都运行上版和新版，平衡线程数与版本的先后顺序。沿用下文分项对照的绑核方案，按 Q_33、7v/Q_2、Q_19、Q_4 的顺序使用从节点 0、2、4、6 开始的插槽组。共 128 次，不并入主表。配对变化先求每轮新版耗时相对上版的变化，再取中位数。[逐轮数据](paired_trials.csv) · [汇总](paired_medians.csv)"
)
table("查询", "线程", "搜索中位数 上版 → 新版 ms", "搜索配对变化", "新版搜索胜场", "增量配对变化")
for x in read("paired_medians"):
    row(
        x["query"],
        x["threads"],
        pair(x["old_search"], x["new_search"]),
        f"{num(x, 'search_paired_change_pct'):+.2f}%",
        x["search_wins"] + "/8",
        f"{num(x, 'ms_paired_change_pct'):+.2f}%",
    )
p("\n## 100 图的阶段时间")
table(
    "阶段",
    "16T 上版 → 新版 ms",
    "16T 变化",
    "32T 上版 → 新版 ms",
    "32T 变化",
    "加速比 上版 → 新版",
    "32T 胜 16T",
)
for k, title in [
    ("init", "初始化"),
    ("search", "搜索"),
    ("span_ms", "完整写回"),
    ("write", "搜索后等待"),
    ("pipeline", "搜索与写回"),
    ("ms", "增量匹配"),
]:
    x = s[k]
    row(
        title,
        *[
            v
            for t in ["16", "32"]
            for v in (
                pair(x["old_sum" + t], x["sum" + t]),
                change(num(x, "sum" + t), num(x, "old_sum" + t)),
            )
        ],
        ratio(x["old_scale"]) + " → " + ratio(x["scale"]),
        x["wins"],
    )
p(f"""
增量匹配包括入口检查、并行初始化、搜索、写回、提交和清理，不含读图。写回区间从首个有效写者到最后一个写者，和搜索有重叠。搜索后等待还包括并行区退出。各阶段独立取中位数，无法直接相加。包括读取输入的整进程耗时另由 /usr/bin/time 记录，合计加速比为 {ratio(g["process_speedup"])}。

32 线程的增量匹配中位数快于 16 线程的查询有 **{g["wins32"]}/100**，逐轮配对获胜 **{g["pair_wins"]}/300**。逐图加速比几何平均由 {ratio(g["old_geo"])} 变为 {ratio(g["geo"])}。合计加速比等于按每张图的 32 线程耗时加权的平均值，长查询的影响更大。下表中间列固定上版权重，只替换每张图的加速比，用于分析耗时分布的影响。
""")
table("阶段", "上版合计", "固定上版权重的估算", "新版合计", "单图加速比提高")
for k, title in [("search", "搜索"), ("ms", "增量匹配")]:
    b, f, n, w = decompose(a, k)
    row(title, ratio(b), ratio(f), ratio(n), w)
p("\n### 哪些查询的扩展性有改善")
p(
    "\n用主表的同一批计时分组。重点四图与启用索引的查询有交集。最后一行保留原始 8v 文件的重复权重，不能替代固定 100 图。"
)
table(
    "分组",
    "图数",
    "32T 搜索变化",
    "搜索加速比 上版 → 新版",
    "32T 增量变化",
    "增量加速比 上版 → 新版",
    "32T 初始化变化",
    "32T 完整写图变化",
)
indexed = {x["query"] for x in copies}
for label, rs in [
    ("重点四图", queries),
    ("其余查询", [x for x in a if x not in queries]),
    ("启用索引", [x for x in a if x["path"][3:] in indexed]),
    ("未启用索引", [x for x in a if x["path"][3:] not in indexed]),
    ("原始 8v 文件", read("complete8v")),
]:
    vals = []
    for k in ["search", "ms", "init", "span_ms"]:
        vals.append(change(total(rs, k + "32"), total(rs, "old_" + k + "32")))
        if k in ("search", "ms"):
            vals.append(
                ratio(total(rs, "old_" + k + "16") / total(rs, "old_" + k + "32"))
                + " → "
                + ratio(total(rs, k + "16") / total(rs, k + "32"))
            )
    row(label, len(rs), *vals)
p("\n### 逐轮波动")
table("轮次", "增量配对胜场", "增量合计加速", "搜索合计加速", "初始化合计加速", "写图合计加速")
for r in read("rounds"):
    if r["group"] == "distinct100" and r["version"] == "new":
        row(
            r["trial"],
            r["ms_wins"],
            *[ratio(r[x + "_ratio"]) for x in ("ms", "search", "init", "span_ms")],
        )
for t in ("16", "32"):
    key = "search" + t
    losses = sorted(
        [x for x in a if num(x, key) > num(x, "old_" + key)],
        key=lambda x: num(x, "old_" + key) - num(x, key),
    )
    p(
        f"\n{t} 线程下有 {len(losses)} 张图的搜索比上版慢。按增加的毫秒数排序，前几项为 "
        + "、".join(
            f"{x['path'][3:]} 增加 {num(x, key) - num(x, 'old_' + key):.2f} ms" for x in losses[:5]
        )
        + "。"
    )
peak = max(
    [r for r in trials if r["path"] in old and r["threads"] == "32"], key=lambda r: num(r, "init")
)
p(
    f"\n32 线程初始化耗时最高的一次来自 {peak['path'][3:]}，该图三轮分别是 "
    + "、".join(
        f"{num(x, 'init'):.2f}" for x in trials if x["path"] == peak["path"] and x["threads"] == "32"
    )
    + " ms。所有记录均保留。"
)
p("""
## 只读邻接的选择性复制

第一轮只在双节点上使用副本，没有限制叶子求值深度。[试验数据](milestone/distinct100.csv)显示，25 张图启用了副本。与关闭索引的[同期对照](milestone/replicas.csv)相比，这批图 32 线程搜索合计减少 4.07%，初始化增加 11.51%，仅 9 张的增量匹配变快。最终版收紧了筛选条件，让单节点也能用摘要，并修复稀疏编号下的空标签访问。第一轮仅供分析，未计入本版成绩。


本版从不同锚边的匹配计划估计复用程度。只为选定的父标签与目标标签组合建立摘要，原始邻居数组仍由所有节点共享。对于单父节点叶子，统计只有一个未决同标签排斥项的访问模式。至少一种模式出现四次，并且至少两处这样的叶子在已绑定六个或更多顶点后才计数，才考虑建立索引，每种父标签只选频次最高且至少出现两次的目标标签。还要求按标签分组、单边标签、没有既有邻居掩码和至少 16,384 条相关更新。该启发式在计划生成时决定，实际使用情况由另一个诊断程序记录。

每个节点为每个顶点预留一个 32 位字，只填入选中的邻接摘要，高 16 位存静态邻居数，低 16 位按邻居编号的低四位记录存在性。65535 表示计数饱和。位图只能证明缺失，可能命中时回到精确检查。增量邻居始终从当前更新能看到的链头读取。副本通过绑核线程分段首次写入分配，限制为每节点 8 MiB、总共 32 MiB。线程组变小或分配失败时可回到共享路径。额外存储不包括邻居数组和每线程可见的增量链头。
""")
n = len(copies)
assert sorted(x["query"] for x in copies) == sorted(x["query"] for x in placements)
p(
    f"固定样本中有 **{n}/100** 张查询图在 32 线程启用副本。对 Amazon 的 403,394 个顶点，两个节点共分配 3,227,152 字节。16 线程在单节点建立一份相同的索引，占 1,613,576 字节。"
)
p("\n### 节点本地索引的边际收益")
p(
    "\n所有实际启用的查询都做三轮独立对照。将最终版本与关闭本地索引的构建在同一组核心交替运行。下表只包含这部分查询。[单节点](single.csv) · [双节点](replicas.csv) · [页面归属](placement.csv)"
)
table("线程", "阶段", "关闭索引 ms", "开启索引 ms", "变化", "开启更快")
for t, group in [(16, read("single")), (32, copies)]:
    for k, title in [
        ("init", "并行初始化"),
        ("search", "搜索"),
        ("span_ms", "完整写图"),
        ("ms", "增量匹配"),
    ]:
        b = total(group, "nocopy_" + k)
        v = total(group, "new_" + k)
        row(
            t,
            title,
            f"{b:.2f}",
            f"{v:.2f}",
            change(v, b),
            f"{win(group, 'new_' + k, 'nocopy_' + k)}/{n}",
        )
p(
    "\n关闭索引时回到原有共享邻接数组。这组实验同时改变了位图过滤和数据放置，无法单独推断 NUMA 放置对耗时的影响。"
)
routes = read("routing_medians")
assert sorted(x["query"] for x in copies) == sorted(x["query"] for x in routes)
p("\n### 单独测量副本读取位置")
p(
    f"\n在同一个 32 线程诊断构建中始终并行初始化两份索引，保持索引内容和过滤逻辑不变。每张图做六轮配对测试，交替选择本节点或全体线程读取同一节点的副本，共享读取时两个节点各选三次。下表为六轮中位数，本地读取在 {int(total(routes, 'local_wins'))}/{6 * n} 对搜索中更快。该实验只测读取位置，不含省下一份副本的潜在收益。[逐轮数据](routing_trials.csv) · [中位数](routing_medians.csv)"
)
table("查询", "共享 → 本地搜索 ms", "搜索变化", "本地搜索胜场", "共享 → 本地增量 ms")
for x in routes:
    row(
        x["query"],
        pair(x["shared_search"], x["local_search"]),
        change(num(x, "local_search"), num(x, "shared_search")),
        x["local_wins"] + "/6",
        pair(x["shared_ms"], x["local_ms"]),
    )
row(
    "合计",
    pair(total(routes, "shared_search"), total(routes, "local_search")),
    change(total(routes, "local_search"), total(routes, "shared_search")),
    "—",
    pair(total(routes, "shared_ms"), total(routes, "local_ms")),
)
looked, resolved, samples, local, unknown = [
    int(total(placements, k)) for k in ("lookups", "resolved", "sampled", "local", "unknown")
]
p(f"""
本次启用索引的 {n} 张图在 32 线程下，开启索引相对关闭索引变化 {change(total(copies,'new_search'),total(copies,'nocopy_search'))}，改为读取本地副本相对集中读取变化 {change(total(routes,'local_search'),total(routes,'shared_search'))}。两项实验的对照条件不同，收益不可直接相减。仅凭索引所在页面是本地页，无法断定复制本身能缩短搜索时间。

单独的诊断程序在搜索前通过 move_pages 查询本进程副本的页归属。系统调用未指定迁移目的地。线程每 128 次访问记录一次地址。共 {looked:,} 次索引访问中，{resolved:,} 次可直接使用静态摘要（{resolved / looked:.2%}），其余需要精确路径。采到 {samples:,} 个地址，本地页 {local:,} 个，未知 {unknown:,} 个。已知样本的本地页比例为 {local / (samples - unknown):.2%}。这是副本本身的页面归属，不代表整个搜索的硬件命中率、远程 DRAM 次数、LLC miss 或内存带宽。机器仍限制硬件计数器访问。不同构建的编译布局可能有影响，接近噪声的差异须谨慎解读。

## 搜索和尾部调度

- 在一次冻结的更新内复用高出度节点的邻居哈希表及其精确大小，减少反复沿增量链计数。单叶和同标签双叶都可缓存完整依赖键。双叶计数通过候选笛卡尔积扣除公共顶点，短列表只解析一次范围。
- 无邻居掩码时，将双父节点范围复用推广到更早的闭环步骤。有掩码时保留原来的早期过滤与拆分。
- 首次捐赠的工作量门槛从 1024 提高到 4096，递归捐赠从 512 提高到 1024，减少小任务唤醒开销。包含至少 128 个候选的共享范围在观察到剩余数量超过 64 时按四个领取，之后按一个领取。保留同节点协助、整块跨节点迁移和父任务等待子任务结束的约束。
- 未引入 Version ID。Safe Update 的前缀可见性、取消后连续前缀修复、并行写回条件不变。
""")
p("### 同批次搜索与调度对照")
p(
    f"\n在 8 张查询上交替运行四种构建，16 和 32 线程各三轮。加上其余已激活查询的复制对照，共 {len(read('control_trials'))} 次。旧调度组只还原原先的捐赠门槛及逐个领取方式。未启用索引时，关闭索引列显示为横线。主表和分项对照的插槽分配可能不同。单位为搜索毫秒数。[详细结果](control_medians.csv)"
)
table("查询", "线程", "上版", "旧调度", "关闭索引", "最终版", "最终版相对上版")
for x in c:
    row(
        x["query"],
        x["threads"],
        f"{num(x, 'old_search'):.2f}",
        f"{num(x, 'oldtail_search'):.2f}",
        f"{num(x, 'nocopy_search'):.2f}" if int(x["replicated"]) else "—",
        f"{num(x, 'new_search'):.2f}",
        change(num(x, "new_search"), num(x, "old_search")),
    )
for t in ("16", "32"):
    batch = [x for x in c if x["threads"] == t]
    v = total(batch, "new_search")
    p(
        f"\n{t} 线程下，8 图搜索合计相对旧调度变化 {change(v, total(batch, 'oldtail_search'))}，相对上版变化 {change(v, total(batch, 'old_search'))}。"
    )
p("""
### 线程收尾时间

单独编译的诊断程序在每个线程停止领取外层块时记录时间。下面用最晚时间减中位时间表示尾部差距。早结束的线程还可以协助和写图，差距不等于空闲时间。第一张表每组只采集一次，诊断开销和运行中的窃取时序会影响结果。[所有线程](workers.csv) · [汇总](tails.csv)
""")
table(
    "查询",
    "线程",
    "中位结束 ms 上版 → 新版",
    "最晚结束 ms 上版 → 新版",
    "差距 ms 上版 → 新版",
    "有效捐赠 上版 → 新版",
)
for x, y in zip(tails[::2], tails[1::2]):
    assert x["query"] == y["query"] and x["threads"] == y["threads"]
    row(
        x["query"],
        x["threads"],
        *[pair(x[k], y[k]) for k in ["median", "last", "gap"]],
        x["shared"] + " → " + y["shared"],
    )
p(
    "\n额外用同样的诊断程序交替执行八轮，每轮对照旧版和新版的 32 线程收尾情况。下表先在轮内算时间差，然后取八轮中位数。有效捐赠只计算至少有一个助手领取分支的批次。[全部 2,048 条线程记录](repeat_workers.csv) · [各轮](repeat_trials.csv) · [中位数](repeat_medians.csv)"
)
table(
    "查询", "尾部差距 ms 上版 → 新版", "差距变小轮数", "最晚结束 ms 上版 → 新版", "有效捐赠 上版 → 新版"
)
for x in read("repeat_medians"):
    row(
        x["query"],
        pair(x["old_gap"], x["new_gap"]),
        x["wins"] + "/8",
        pair(x["old_last"], x["new_last"]),
        x["old_shared"] + " → " + x["new_shared"],
    )
p("""
## 环境、验证与复现

使用[八路 Xeon Platinum 8160](cpu.txt)、GCC 12.4、Release、OpenMP safe_parallel。16 线程固定在一个插槽的 16 个物理核，32 线程增加相邻插槽的 16 个物理核，四组实验并发、核心不重叠。关闭初始匹配和自动调优。Amazon AZ 初始边数为 2,199,067，插入流含 244,341 条边。每个查询只处理相关且需要应用的更新。

这里的 100 张图是同一张 Amazon 数据图上的不同查询图。固定 100 张查询图包括 71 张 8v、15 张 6v 和 14 张 7v，标签同构去重。额外保留原始 8v 全部 100 个文件，其中有 28 个重复文件。两套清单合计 129 个不同文件，每档交替计时三次，共 774 次。主表的上版数据来自上轮同机三轮中位数。[查询与绑核清单](catalog.csv) · [逐轮统计](rounds.csv)
""")
p(f"""
每次计时都核对正负匹配数、实际应用更新数和 unsafe 计数。另跑上版 32 线程和新版 16、32 线程，逐字节比较 {int(total(a, "applied")):,} 条参考记录中的输入位置与累计计数，并对 300 次物理图结果检查邻接、度数、标签及边数。没有逐个枚举所有映射。[逐图哈希](trace_hashes.csv)

额外测试覆盖计数截断、重复插入、非法输入、前缀缺口、单块递归窃取、团队缩小和不同绑核方案。新增 12 组单节点和双节点测试，检查不连续顶点编号、位图碰撞、动态排斥、65,535 饱和回退和计数上限。

在完整仓库中设置 AZ 指向含 data_graph、8v、7v 和 6v 的 Amazon 数据目录，使用同样的 CPU 编号执行 [run-amazon.sh](run-amazon.sh)。本次各阶段分别运行并检查，未从头再跑一遍整合脚本。复现需要保留 Git 提交历史，以及上轮报告目录中的基线数据。使用 Linux、GNU Make、CMake、g++-12、Python 3、GNU time 和允许查询本进程页归属的系统。下载 [Amazon.html](Amazon.html) 后可离线查看。
""")
Path("RESULTS.md").write_text("\n".join(out).rstrip() + "\n")
