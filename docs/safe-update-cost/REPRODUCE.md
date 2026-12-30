# 复现运行时代价模型实验

代码比较固定在 `4cabbf0` 的 `auto` 和 `67b127c` 的 `cost`。前者使用上一轮最后一版单环优化，后者包含新的代价模型和搜索内核。两个可执行文件使用相同的 [CPU 计时入口](../safe-update-index/bench.cpp)。上轮发布的 `cycle` 二进制与本轮实际使用的 `before` 的 SHA-256 相同。编译路径和工具链可能改变文件摘要。

## 数据和编译

从包含历史提交的仓库根目录运行。先按[数据准备说明](../safe-update-cross/REPRODUCE.md)构建可信的缓存和查询清单，令 `WORK` 指向该目录。从 2,000 个文件中排除 49 个断连输入。所有 1,951 个连通文件都进入测试，其中 165 个文件由加载器合并重复边。Orkut-R 使用原删除流的逆向插入。缓存校验包括每种图的基本统计、增量流和查询摘要。对计数有影响的重复输入处理见[上轮说明](../safe-update-balance/README.md)。

```bash
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
study="$PWD/docs/safe-update-cost"
balance="$PWD/docs/safe-update-balance"
index="$PWD/docs/safe-update-index"
cross="$PWD/docs/safe-update-cross"
scratch=$(mktemp -d)
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"
for rev in 4cabbf0 67b127c; do
    src="$scratch/$rev"
    mkdir "$src"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$src"
    root="$src/ParaCOSM/CSM"
    cmake -G 'Unix Makefiles' -S "$root" -B "$src/cpu" \
        -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$src/cpu" --target csm -j8
    bash "$index/build.sh" "$root" "$src/cpu" "$src/bench" -DINDEXED_SAFE
done
before="$scratch/4cabbf0/bench"
release="$scratch/67b127c/bench"
build="$scratch/67b127c/cpu"
cmake --build "$build" --target safe_update_invariants -j4
OMP_WAIT_POLICY=PASSIVE ctest --test-dir "$build" --output-on-failure
OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=32 python3 \
    "$scratch/67b127c/ParaCOSM/CSM/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 cost
OMP_WAIT_POLICY=PASSIVE python3 -B ParaCOSM/CSM/scripts/check_cost.py "$build/bin/csm"
python3 "$balance/prefixes.py" "$WORK" "$release" "$scratch/prefixes.csv" --layout cost
```

## 测量和核对

实际机器为八插槽 Xeon Platinum 8160，使用 GNU C++ 12、C++20、OpenMP、oneTBB 和 Linux。见[拓扑](../safe-update-cross/cpu.txt)。每个线程使用一个独立物理核的一个硬件线程。四个通道分别使用节点对 0/1、2/3、4/5、6/7。每个通道给 16 线程分配首个插槽的 16 个核，给 32 线程分配两个插槽各 16 个核。拓扑不同时需相应调整 [matrix.py](../safe-update-index/matrix.py) 和 [check_trace.py](../safe-update-index/check_trace.py) 的核号。脚本使用 `OMP_PROC_BIND=true`、`OMP_DYNAMIC=FALSE` 和显式 `GOMP_CPU_AFFINITY`。每个输入的 8 种配置在同一通道串行执行，交替版本、算法和线程数的顺序。上轮历史耗时仅用于在通道间分配文件，不传给搜索程序。未锁频。

```bash
python3 "$balance/run.py" "$WORK" "$before" "$release" "$scratch/paired" --cost
python3 "$study/analyze.py" "$scratch/report" --export "$scratch/paired"
OPENBLAS_NUM_THREADS=1 python3 "$study/static.py" "$WORK" \
    "$scratch/report/trials.csv" "$scratch/report/static.csv" --workers 8
OPENBLAS_NUM_THREADS=1 python3 "$study/limits.py" "$WORK" \
    "$scratch/report/trials.csv" "$scratch/report/limits.csv" --workers 8
```

每条记录对应新进程。恢复图和准备查询在增量计时之外，计时从构造执行器开始，直到 Safe Update 返回。6 秒限制作用于增量阶段。计时用例关闭 trace 和图验证。单独的前缀检查在每个数据集和查询规模上抽取一个有相关更新的文件，运行前 4,096 条物理更新，开启物理图校验并对照既有逐条 trace 的 SHA-256。合成测试另覆盖截断、去重和多分区。最后单独执行当前分支的 check_cost.py，补充验证候选域为 64 时使用位集、65 时退回 DFS。

统计脚本使用 Python 3.10 以上的标准库。直接执行 `python3 docs/safe-update-cost/analyze.py` 可从提交的 trials.csv 重建汇总。脚本要求每个配置都有唯一记录，核对成功执行的处理条数、匹配数、变化次数、累计回绕次数、触顶次数和最终边数，并与历史成功答案交叉检查。超时没有答案和阶段计时。以相同算法、两个版本和两个线程数全部完成的文件计算时间比。阶段表是相同文件的时间之和，除 wall 为秒，其余时间字段均为毫秒。write 是未与搜索重叠的写图时间，span_ms 是写图完整跨度。

静态检查需要 NumPy，本次使用 1.26.4。它读取 LSBench 的初始图与完整插入流，以独立的数组运算在两个静态图上消去叶节点，通过容斥处理同一数据顶点不能重复使用的约束。计数可能超出 64 位，因此在可能溢出前提升为 Python 整数。这个检查只适用于未触发逐更新截断的简单查询，核对最终增量，不验证每一条中间更新。对未触顶输入，验证公式为
`final - initial = pos + wraps * 2^64`。

[limits.py](limits.py) 单独处理评测子集里 32 线程新版超时和触顶的 LSBench 文件。对触顶文件计算静态差值，并与含进位的截断结果比较。对超时文件只做结构筛查。用最终图的边类型度数和两轮邻居约束计算候选域，先看小域绑定是否可行，再检查剩余角色的相等划分是否超过 32 项或产生环。每个文件只记录遇到的第一种限制。静态筛查按同类边的数量过滤，在线初筛只要求类型存在，因此分类只用于诊断，不能直接当作在线回退原因。

## 补测

主矩阵结束后，按数据集和算法选择新旧版都完成的查询中增量时间增加和减少最多的输入、从超时转为完成且新版耗时最短的输入，以及全部新增超时输入。只用评测子集。对入选输入在原通道复测两种线程数和两个版本，各运行三次，时限放宽到 12 秒。只有全部重复都完成才报告中位数。

消融使用单独的可执行文件，应用 [factorial.patch](factorial.patch)。同一份代码中交叉切换原有候选列策略和原有拆分规则，保留新版局部连接、按锚边选序和任务优先级。四个处理组的 `cost` 两项都使用新策略，`old-index` 和 `old-split` 分别恢复一项，`old-both` 恢复两项。它们只用于测量，不是正式可执行文件提供的额外选项。每个数据集和查询规模仅从八种主配置都完成的评测输入中取样，先取 rank 最小的索引决策变化样本，再取新版总拆分次数最多的非零样本。两者都不存在时取第一个对照。选择依赖首轮观测，消融结果不外推至全量输入。

```bash
python3 "$study/repeat.py" "$WORK" "$before" "$release" "$scratch/report/trials.csv" "$scratch/repeats"
mkdir "$scratch/ablate"
git archive 67b127c ParaCOSM/CSM | tar xf - -C "$scratch/ablate"
patch -d "$scratch/ablate" -p1 < "$study/factorial.patch"
src="$scratch/ablate/ParaCOSM/CSM"
cmake -G 'Unix Makefiles' -S "$src" -B "$scratch/ablate/cpu" \
    -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$scratch/ablate/cpu" --target csm -j8
bash "$index/build.sh" "$src" "$scratch/ablate/cpu" "$scratch/factorial" -DINDEXED_SAFE
python3 "$study/factorial.py" "$WORK" "$scratch/factorial" "$scratch/report/trials.csv" "$scratch/treatments" --reps 3
```

在提交的结果目录运行 `python3 verify.py` 可复核主测、静态答案、前缀摘要、结构筛查记录和四组补测。再运行 `python3 analyze.py` 和 `python3 chart.py` 可重建表格和图片，绘图使用 Matplotlib 3.9.4。

## 备选顺序的试跑预算

在主矩阵跑到 rank 60 之后，另取 Amazon 和 LiveJournal 的评测子集且 rank 小于 60，选取 16 线程新增超时的输入，并从所有主配置都完成且没有命中局部位集的输入中，分别选取两算法 32 线程合计耗时改善和恶化最多的文件。按 SHA-256 去重。主实验的第二条通道完成后，用它的两个插槽运行该补测。其他通道的主任务仍可运行。

[bounded.patch](bounded.patch) 仅对试跑期的备选顺序设置 65,536 个 DFS 工作单位的软预算。超支时撤销部分计数，在同一可见前缀上用原顺序重新计算，试跑成本包含重试。编译方法沿用上一节的独立副本，改用该补丁和输出文件名 `bounded`。在同一实验二进制上交替执行 `cost` 和 `bounded`，两算法各测 16、32 线程，每种配置三次，单次时限 12 秒。它是针对回退的诊断，未改变主矩阵的代码。

```bash
python3 "$study/bounded.py" "$WORK" "$scratch/bounded" "$scratch/report/trials.csv" "$scratch/warmup"
```

## 同一前缀上试跑两种顺序

从 12 秒复测的输入中选出主矩阵中两种算法的新版在 32 线程都完成、都构建位列、都未命中局部连接的文件。按查询摘要去重，保留 4 个输入。使用 [calibration.patch](calibration.patch) 重复消融的独立编译步骤，输出为 `calibration`。该补丁在同一个实验二进制中比较默认的交替试跑和有候选列时在同一前缀上成对试跑，保留其他新版策略。每次时限 12 秒，每种配置运行三次。每个输入占一对插槽。

```bash
python3 "$study/bounded.py" "$WORK" "$scratch/calibration" "$scratch/report/trials.csv" \
    "$scratch/calibration-out" --calibration
```
