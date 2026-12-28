# 复现实验

## 数据、构建与执行

使用 [上一轮输入和运行环境](../safe-update-cross/REPRODUCE.md) 与[相同的文件顺序](../safe-update-cross/MATRIX.md)。需要完整 Git 历史、事先准备的原始图与查询、Bash、Python 3.10+、g++-12 和项目编译依赖。Node.js 用于交互页面断言。WORK 放在有足够空间的本地磁盘，计时器用的原生二进制缓存只用于本机可信数据。测试脚本按这台八插槽机器绑定 CPU，换机器需要先按物理核拓扑修改绑核。

```bash
export DATASETS_ROOT=/path/to/datasets
export WORK=/path/to/empty/scratch
run=docs/safe-update-adaptive/run.sh
bash "$run" setup
bash "$run" suite
bash "$run" sanitizers
bash "$run" az
bash "$run" ls
bash "$run" prior
bash "$run" main
bash "$run" rep
bash "$run" long
bash "$run" report
bash "$run" adverse
bash "$run" extras
bash "$run" report
```

setup 复用[上轮构建](../safe-update-cross/run.sh)和原始输入、缓存、分类、查询目录的校验。初始对象来自 0bbce27。再用 [link-eval](link-eval) 为两个可执行文件都换入 b1da6c8 的 inter_executor.cpp 和 parallel_graphflow.cpp 对象。与 b1da6c8 对比，CSM 中其余有差异的翻译单元只有 safe_updates.cpp。goldf 使用 b1da6c8 对应的 candidate.cpp，switchf 使用 [engine.txt](engine.txt) 锁定的源文件。两者都以 [runfast.cpp](../safe-update-cross/runfast.cpp) 代替命令行 main。两版 CLI 也保留，便于检查。通过 [本次摘要](adaptive.sha256) 核对输入源码。编译选项中的调试路径等会使重新生成的二进制摘要不同。脚本创建自己的校验文件并在后续执行时检查。

原始图的顶点、邻接和整条更新流先恢复为独立、可修改的图。Preprocessing 后才开始增量计时，包含分类、在线试跑、图写入和归并。限时对准整个增量调用。秒数记录在 cap 列，limit=0 表示完整更新流。每次更新结果上限用 UINT_MAX。逐次调用另记进程 wall，包含图恢复。只把进程已发出 READY 且因定时器退出的情形记为 timeout。错误返回、外层 watchdog 或答案不一致均会导致验证失败。

[启动器](../safe-update-cross/screen.py) 按查询排名和路径散列轮转分配四条通道。同一文件的版本和线程数组合在同一通道串行交替执行，第二轮反转顺序。每条通道从插槽 0、2、4、6 之一开始。16 线程占单插槽 16 个物理核，32 线程跨相邻两个插槽各用 16 个核。每个插槽的 CPU 编号取 48 倍插槽序号加上 0、2、…、30。主矩阵和复测不同时运行。开发与消融阶段部分验证在其余核并行。主矩阵中有一次后续原型的短时编译，限制在每隔一个插槽的最后一颗备用物理核。均可能竞争内存带宽。机器为共享环境，没有锁定频率。

[矩阵脚本](matrix.py) 将 0–99 的排名分成 6 段，每段后先核验再发布 main.csv。第二轮和第三轮使用原来排名 10–29 一段的通道分配，rep.csv 包含对应的第一轮。长限时单独输出 rtlong.csv。运行中断后可重新执行同一阶段，完成文件会按可执行文件和输入摘要复用。独立重复整套实验时请使用新的 WORK。试验记录在 WORK/exp，各组 CSV 在 WORK，汇总写到 WORK/report。adverse 要求 report 已生成，用主对照的标记名单进行独立复测。extras 使用相同名单执行补充试验。第二次 report 包括这些对照。重复测量不覆盖第一次成绩。

## 只重算已发布结果

在仓库根目录执行以下命令即可，无需原始图和编译环境。脚本读取相邻目录冻结的查询目录、同构类和可应用更新数，沿用同一对照统计与可视化实现。旧工具中的 reff 和 candidatef 为内存中的列名映射。导出的原始数据始终保留 goldf 和 switchf 及各自的 SHA-256。

```bash
python3 docs/safe-update-adaptive/report.py --out /tmp/pcsm-adaptive-report
```

- [main.csv](main.csv)、[rep.csv](rep.csv)、[rtlong.csv](rtlong.csv) 保留超时和各配置的完整测量。第一轮还含开发组和按加载器语义合并重边组。评价集取 valid=ok 且 rank≥10。test_active 另要求有实际应用的更新。
- [pairs.csv](pairs.csv) 按文件整理，summary 的 speed16、speed32、scale_old 和 scale_new 在各自共同完成的文件上计算。common 列要求四个配置均完成。多轮组只有某一配置所有重复都完成才计算其均值。超时没有搜索或写入分段耗时，不能填零。restricted 仅用于限时成本，每次计入 min(实测时间, 限时)，超时计满。
- [intervals.csv](intervals.csv) 沿用[按同构类整组抽样](../safe-update-cross/uncertainty.py)的 2,000 次 bootstrap。它刻画查询类别构成带来的变化，单轮测量噪声另看复测。
- [regressions.csv](regressions.csv) 列出完成损失，或同时慢超过 20% 和 10 ms 的文件。比较 16 线程旧新、32 线程旧新，以及新版 16→32 的扩展。它和[计划](PLAN.md)的组级 5% 保护线是两个口径。
- 原始 [audit.csv](../safe-update-cross/audit.csv) 和 [eligibility.csv](../safe-update-cross/eligibility.csv) 独立提供输入规模及每图应应用的更新数。完整性检查比较处理更新数、应用数、改变结果的更新数、正负计数、作业数和最终图边数。计数相等不保证每次映射相等，补充的 SHA-256 追踪比较了每个已应用位置及累计结果。

## 正确性和消融

[suite](tests-adaptive) 比较每个已应用前缀的输出并核对写回，覆盖原测试、随机小图独立枚举、强制回退、按类型压缩邻接、标签冲突、稀疏 ID、重复更新、单次截断和 NUMA 窃取。小图复制成互不相连的分量以触发并行路径。sanitizers 只对改动的翻译单元打开 ASan 与 UBSan，关闭泄漏检查。[逐更新测试](trace_table.py) 对排名 0–2 的简单连通输入同时运行 4,096 条前缀与完整流，使用 16 线程、12 秒闹钟。两版均完成时比较轨迹。另有 [32 线程的普通和写图校验路径](graph_checks.py)，每个数据集选一份有更新的输入。

[消融](ablate.py) 只改变新增配对选择路径。priorf 固定默认，otherf 固定尝试备选，带类型的固定备选仍保留超预算时逐次回退。nofilterf 保留角色位图的构建但跳过剪枝。stressf 把工作量阈值降低到 256 和 1，只做正确性测试。az、ls、prior 的输入和时限可查 [controls-adaptive](controls-adaptive)。[早期负结果和构建方式](pilot/README.md) 单列。开发集、历史回退组和第一个版本的正式评价集存在交集，不能把它们加总成独立样本。

## 后续验证

[follow](follow) 与 [recalibrate](recalibrate) 只生成实验用的对照翻译单元，不改变主实验程序。额外控制比较从已冻结的 switch.cpp 生成。编译出的二进制仍链接同一个驱动与通用对象。15 个基线、冻结和对照翻译单元可用[源码摘要](adaptive-sources.sha256)核对。各实验都和同一轮、同一通道的 switchf 对照，不能拿另一轮的耗时相除。判定异常的试验组有意选取首轮表现不佳的文件，受选择偏差和均值回归影响。编译部分变体时使用了备用核心。

按上述顺序执行 adverse 与 extras，然后运行 report。已有 CSV 时仅需执行本页的 Python 报告命令。[follow_report.py](follow_report.py) 会校验各组的输入集合、线程、时限、重复、通道、二进制摘要和已完成的答案。诊断脚本的主比较表 [follow_summary.csv](follow_summary.csv) 以 switchf 为基准，ratio 为 switchf 时间除以对照时间，大于 1 表示对照更快。每组仅看有相关更新的文件。对照表 [policies.csv](policies.csv) 则提供 control_ms / adaptive_ms 和 control_search / adaptive_search，大于 1 表示自适应更快。两表保留两侧原始合计，不能混用比值方向。

## 只编译交替采样对照

在已经完成 setup 的同一 WORK 内，可以跳过补充测量，直接运行以下命令。产物 interleave-cli 和 switch-cli 使用相同的命令行参数，前者仅将紧凑分组路径换回不同更新上的交替采样，单顶点标签的类型搜索保留新配对策略。两者都不读取输入名称来做选择。构建流程依赖 GNU Make 的 CMake 链接文件。以下示例假设已经设置 QUERY、GRAPH、UPDATES。

```bash
bash docs/safe-update-adaptive/run.sh variants
"$WORK/interleave-cli" -a parallel_graphflow -m safe_parallel -t 32 \
    -q "$QUERY" -d "$GRAPH" -u "$UPDATES" --report-initial 0 --auto-tuning 0
```

[逐更新对照](recheck_trace.py)根据 20 秒组中的双方完成情况确定复查集合，开启写图验证和逐更新输出。该阶段的耗时含校验开销，不用于合计性能。校准试验的 16 线程和 32 线程分开运行。最后再调整程序顺序复测 Amazon 32 线程，并用四个数据集排名 10–13 的固定子集检查交替采样对照。所有补充试验都保留各自的基线。
