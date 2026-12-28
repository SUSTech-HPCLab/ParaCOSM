"""Build the report from the published tables, without importing benchmark logs."""

from summarize import read, total, num, focus, win, Path

rows = read("matched100")
m = {(r["group"], r["stage"]): r for r in read("matched_stages")}
s = {r["stage"]: r for r in read("stages") if r["group"] == "fixed100"}
c = read("control_medians")
pages = read("placement")
tails = read("tails")
out = []
p = out.append


def table(*names):
    p("\n| " + " | ".join(names) + " |")
    p("|:---|" + "---:|" * (len(names) - 1))


def row(*xs):
    p("| " + " | ".join(map(str, xs)) + " |")


def ratio(v):
    return f"{float(v):.3f}×"


def percent(x):
    return f"{float(x):+.2f}%"


def pct(a, b):
    return percent(100 * (float(a) / float(b) - 1))


def time(x):
    return f"{float(x):.2f}"


def pair(a, b):
    return time(a) + " → " + time(b)


def scaling(r):
    return ratio(r["baseline_ratio"]) + " → " + ratio(r["new_ratio"])


def change(r):
    return percent(r["change32"])


def gain(g, k):
    return change(m[g, k])


def select(q):
    return next(x for x in rows if x["path"][3:] == q)


p("# Safe Update 的并行索引构建与按剩余工作量拆分")
p(
    "\n[交互图](Amazon.html) · [固定 100 图](matched100.csv) · [分组数据](matched_stages.csv) · [本轮上版计时](baseline_trials.csv) · [新版计时](trials.csv) · [逐更新校验](trace_hashes.csv) · [复现脚本](run-amazon.sh)"
)
p(f"""
本轮在相同机器和绑核方案下重测 [c674227](https://github.com/SUSTech-HPCLab/ParaCOSM/commit/c674227c50f605dd659c31b8a6e4c8e75186f7eb)，与[新版执行器](https://github.com/SUSTech-HPCLab/ParaCOSM/commit/fee6906b39515868f3a0a211c7431f070ad126d4)对比。固定 100 图上，32 线程搜索合计变化 **{gain("fixed100", "search")}**，增量匹配变化 **{gain("fixed100", "ms")}**。搜索 16→32 加速比 {scaling(m["fixed100", "search"])}，增量匹配 {scaling(m["fixed100", "ms"])}。

新版 32 线程在 {s["search"]["wins"]}/100 张图的搜索、{s["ms"]["wins"]}/100 张图的增量匹配上快于新版 16 线程。按同轮号配对，增量匹配共赢 {sum(int(r["wins"]) for r in rows)}/300 次。与复测上版相比，32 线程搜索在 {m["fixed100", "search"]["wins32"]}/100 张图加快，增量匹配在 {m["fixed100", "ms"]["wins32"]}/100 张图加快。

两档线程都用同一版代码。16 线程的搜索变化为 {percent(m["fixed100", "search"]["change16"])}，32 线程为 {gain("fixed100", "search")}。因此需要分开看搜索耗时和扩展性，后者还取决于 16 线程改善的幅度。

## 重点查询

单位为 ms。各版本逐图取三轮中位数。历史列来自[上轮记录](../safe-update-tail/README.md)，百分比以本轮复测上版为分母。
""")
table(
    "查询",
    "搜索 16T 复测 → 新版",
    "搜索 32T 历史",
    "搜索 32T 复测 → 新版",
    "32T 变化",
    "搜索加速比 复测 → 新版",
    "新版增量 16T → 32T",
)
for q in focus:
    r = select(q)
    row(
        q,
        pair(r["repeat_search16"], r["search16"]),
        time(r["old_search32"]),
        pair(r["repeat_search32"], r["search32"]),
        pct(r["search32"], r["repeat_search32"]),
        ratio(num(r, "repeat_search16") / num(r, "repeat_search32"))
        + " → "
        + ratio(num(r, "search16") / num(r, "search32")),
        pair(r["ms16"], r["ms32"]),
    )
p(
    f"\n三张图合计的 32T 搜索变化 {gain('focus', 'search')}，加速比 {scaling(m['focus', 'search'])}。其余 97 图的搜索变化 {gain('other', 'search')}，加速比 {scaling(m['other', 'search'])}。"
)
p("\n### 回退前的水平")
p(
    "\n为判断是否收复了此前损失的时间，再与更早的 [44e5dff](../safe-update-locality/README.md) 比较。下列参考值取自上轮逐图表中的 old_search32 列，未在本轮重新测量这一更早版本。"
)
table("查询", "回退前 32T 搜索 ms", "本轮新版 ms", "新版相对回退前")
prior = {r["path"][3:]: r for r in read("previous/distinct100")}
for q in focus:
    x = prior[q]["old_search32"]
    y = select(q)["search32"]
    row(q, time(x), time(y), pct(y, x))
p("\n## 固定样本阶段耗时")
table(
    "阶段",
    "16T 复测 → 新版",
    "16T 变化",
    "32T 复测 → 新版",
    "32T 变化",
    "16→32 加速比",
    "加速比提高图数",
)
for k, title in [
    ("init", "初始化"),
    ("search", "搜索"),
    ("span_ms", "完整写图"),
    ("write", "搜索后等待"),
    ("pipeline", "搜索与写图"),
    ("ms", "增量匹配"),
    ("wall_s", "整个进程（秒）"),
]:
    r = m["fixed100", k]
    row(
        title,
        pair(r["baseline16"], r["new16"]),
        percent(r["change16"]),
        pair(r["baseline32"], r["new32"]),
        change(r),
        scaling(r),
        r["better_scale"],
    )
p(f"""
合计加速比等于各图 16T 中位数之和除以 32T 中位数之和。逐图增量匹配加速比几何平均由 {ratio(m["fixed100", "ms"]["baseline_geo"])} 变为 {ratio(m["fixed100", "ms"]["new_geo"])}。增量匹配包含检查、初始化、搜索和写图、提交与清理，不含加载输入。完整写图是首位有效写者开始到最后一位结束的跨度，和搜索重叠。搜索后等待包含并行区退出。各阶段独立取中位数，不能直接相加。进程时间来自 /usr/bin/time，包含装载数据，表中是单个进程耗时之和。

### 与历史记录的差异

主表的两个版本分批执行，先完成新版，随后做校验和独立对照，最后用相同顺序复测上版。额外复测是因为上轮到本轮不同绑核组的时间变化并不一致。下表区分同一旧版跨轮的变化和代码差异。各组负责不同查询，无法仅凭这张表判断硬件差异。
""")
table(
    "起始节点",
    "图数",
    "16T 搜索历史 → 复测",
    "32T 搜索历史 → 复测",
    "32T 复测 → 新版",
    "16T 初始化历史 → 复测",
    "32T 初始化历史 → 复测",
)
for g in ["node0", "node2", "node4", "node6", "fixed100"]:
    r = m[g, "search"]
    j = m[g, "init"]
    row(
        g,
        r["n"],
        pct(r["baseline16"], r["history16"]),
        pct(r["baseline32"], r["history32"]),
        change(r),
        pct(j["baseline16"], j["history16"]),
        pct(j["baseline32"], j["history32"]),
    )
p(
    "\n与历史记录直接比较可查[固定样本](distinct100.csv)、[全部 8v 文件](complete8v.csv)和[分阶段统计](stages.csv)。"
)
for k in ["search", "ms"]:
    r = m["fixed100", k]
    p(
        f"\n相对历史记录，{'搜索' if k == 'search' else '增量匹配'} 32T 用时变化 {pct(r['new32'], r['history32'])}，加速比 {ratio(r['history_ratio'])} → {ratio(r['new_ratio'])}。"
    )
for t in ("16", "32"):
    losses = sorted(
        [r for r in rows if num(r, "search" + t) > num(r, "repeat_search" + t)],
        key=lambda r: num(r, "repeat_search" + t) - num(r, "search" + t),
    )
    p(
        f"\n{t} 线程搜索有 {len(losses)} 张图慢于复测上版。耗时增加较多的有 "
        + "、".join(
            f"{r['path'][3:]} 增加 {time(num(r, 'search' + t) - num(r, 'repeat_search' + t))} ms"
            for r in losses[:5]
        )
        + "。"
    )
p("""
## 实现与独立对照

### 融合索引构建

依旧根据锚边计划的标签复用和绑定深度选择只读索引。打包 1,024 个顶点的邻接块后，原工作线程直接在自己的 NUMA 节点构造该块摘要，记录来源地址。并行区结束后，其他节点只拉取缺少的块，单节点跳过复制。每块只计算一次，不再单独遍历整图生成每份摘要。保留每节点 8 MiB 和合计 32 MiB 的上限。扫描同一更新流的初始化线程上限由 8 调至 4，剩余线程可以提前开始打包。

下表仅包含实际启用索引的八张图。单独构建对照只恢复旧的索引构建方式。使用同样的初始化扫描上限、搜索和写回逻辑，每档交替运行三轮。详见[原始数据](control_trials.csv)和[中位数](control_medians.csv)。
""")
table("线程", "阶段", "单独构建 ms", "融合构建 ms", "变化", "融合更快")
for t in ("16", "32"):
    group = [r for r in c if r["threads"] == t and r["separate_init"]]
    for k, title in [
        ("init", "初始化"),
        ("search", "搜索"),
        ("span_ms", "完整写图"),
        ("ms", "增量匹配"),
    ]:
        x = total(group, "separate_" + k)
        y = total(group, "new_" + k)
        row(t, title, time(x), time(y), pct(y, x), str(win(group, "new_" + k, "separate_" + k)) + "/8")
p(f"""
独立诊断在 32 线程下直接从原始图重算，逐字核对两份索引的 {int(total(pages, "verified_words")):,} 个 32 位字，覆盖空槽、未选标签、计数和位图。搜索前通过 move_pages 查询页面归属，不迁移页面。每线程每 128 次访问采一个地址，{int(total(pages, "samples")):,} 个样本中有 {int(total(pages, "unknown"))} 个未知，其余的本地页比例为 {total(pages, "local") / (total(pages, "samples") - total(pages, "unknown")):.2%}。这只衡量索引页面位置，无法换算成远程 DRAM 或 LLC miss。[分块与页归属](placement.csv)

### 搜索与动态拆分

- 对最后两层单父节点搜索，当叶子的同标签排斥都已确认为必需邻居时，直接用静态度和当前可见增量计数。短邻接表存在两个已绑定的排斥项时只扫描一次。单叶没有未决排斥项时跳过缓存探测，按需建表的静态长度门槛从 16 调到 64。
- 每访问八个兄弟分支采样一次下层 DFS 工作量。首次和递归拆分至少先观察 512 和 256 个工作单位。仅在本节点有空闲线程，且估算剩余工作分别至少为 4,096 和 1,024 个工作单位时尝试共享。估算使用已访问兄弟的平均工作量，不读取未来更新。
- 每次领取量为 512 除以估算的单分支成本，取整限制在 1 到 8 之间。当观测到剩余候选数不超过两轮领取量时，切换到逐个领取。参与人数使用发布时的空闲助手数加上任务所有者。
- 至少 24 线程时将外层更新块从 16 缩至 8 条。前缀恢复和分区对齐使用同一粒度。保留 Safe Update 的前缀可见性、同节点子树协助、并行写图入口和提交逻辑。执行器没有 Version ID 或按查询编号分支。

固定拆分对照只还原上版的搜索树捐赠和领取方式，保留新版的外层块和叶子优化。三组搜索时间均来自同批次轮换运行，单位为 ms。
""")
table("查询", "线程", "上版", "固定拆分", "动态拆分", "相对固定拆分", "相对上版")
for x in c:
    if x["fixed_search"]:
        row(
            x["query"],
            x["threads"],
            time(x["old_search"]),
            time(x["fixed_search"]),
            time(x["new_search"]),
            pct(x["new_search"], x["fixed_search"]),
            pct(x["new_search"], x["old_search"]),
        )
for t in ("16", "32"):
    group = [x for x in c if x["threads"] == t and x["fixed_search"]]
    p(
        f"\n{t} 线程的八图搜索合计相对固定拆分变化 {pct(total(group, 'new_search'), total(group, 'fixed_search'))}，相对上版变化 {pct(total(group, 'new_search'), total(group, 'old_search'))}。不同构建可能存在编译布局差异，小幅波动需谨慎解读。"
    )
p("""
### 搜索尾部

另用两份带相同诊断的程序交替运行四轮。尾部差距等于每轮最晚结束外层任务的时间减去该轮中位时间，表格取四轮中位数。提前结束的线程仍可帮助搜索或写图，差距不等于空闲时间。实际领取次数为所有参与者四轮合计，包含任务所有者。[线程记录](workers.csv) · [各轮直方图](diagnostics.csv) · [汇总](tails.csv)
""")
table(
    "查询",
    "差距 ms 上版 → 新版",
    "有效共享批次 上版 → 新版",
    "领取次数 上版 → 新版",
    "新版单次领取数量",
)
for r in tails:
    sizes = [str(i) for i in range(1, 9) if int(r["new_batch" + str(i)])]
    row(
        r["query"],
        pair(r["old_gap"], r["new_gap"]),
        r["old_shared"] + " → " + r["new_shared"],
        r["old_claims"] + " → " + r["new_claims"],
        "、".join(sizes) or "无",
    )
for r in tails:
    if int(r["old_claims"]) + int(r["new_claims"]) == 0:
        p(
            f"\n{r['query']} 在两版的四轮诊断都没有领取共享分支。外层负载分配和叶子计数路径仍会影响其耗时，无法把该图的收益归给搜索树窃取。"
        )
p(
    "\n有效共享批次数和收尾差距来自完整新旧版本的对照。搜索路径和外层粒度也有变化，单独评估动态策略时应以上面的固定拆分对照为准。"
)
p(f"""
## 实验范围和验证

[八路 Intel Xeon Platinum 8160](cpu.txt)，GCC 12.4 Release，OpenMP safe_parallel。16 线程固定单插槽的 16 个物理核，32 线程增加邻接插槽的 16 个物理核。四组使用互不重叠的核心。关闭初始匹配和自动调优。输入是一张 Amazon 数据图，初始 2,199,067 条边，插入流共 244,341 条。100 张图指固定的标签同构去重查询图，包含 71 张 8v、15 张 6v 和 14 张 7v。另补齐原始 8v 全部文件，两套合并为 129 个路径。[查询哈希及绑核](catalog.csv)

每个版本 129 × 2 × 3 = 774 次计时。逐次检验正负匹配、实际应用更新数及 unsafe 计数。另在固定样本比较上版 32 线程和新版 16、32 线程的 {int(total(rows, "applied")):,} 条逐更新参考记录。三份字节序列一致，300 次图结构校验通过。这些验证核对累计计数和图结构，没有逐个保存所有匹配映射。[校验哈希](trace_hashes.csv)

新增[叶子路径穷举测试](../../ParaCOSM/CSM/scripts/check_leaf_runs.py)，48 个随机种子在 16、32 线程和两种计数上限下共做 192 次比较。其他检查覆盖稀疏编号、位图碰撞、计数饱和、单块递归、重复插入和取消后的前缀缺口。

在含上述两个提交历史的仓库中，使用 Linux、GNU Make、CMake、g++-12、Python 3、GNU time 和相同的 CPU 编号，将 AZ 设为含 data_graph、6v、7v、8v 的数据目录，执行 [run-amazon.sh](run-amazon.sh)。页归属诊断需要系统允许查询本进程的页面。实验各阶段已分别执行和验证，整合脚本未再从头重跑。下载 Amazon.html 可离线交互。
""")
Path("RESULTS.md").write_text("\n".join(out).strip() + "\n")
