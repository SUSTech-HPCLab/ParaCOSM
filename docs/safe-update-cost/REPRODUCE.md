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
python3 "$balance/prefixes.py" "$WORK" "$release" "$scratch/prefixes.csv" --layout cost
```

## 测量和核对

实际机器为八插槽 Xeon Platinum 8160，使用 GNU C++ 12、C++20、OpenMP、oneTBB 和 Linux。见[拓扑](../safe-update-cross/cpu.txt)。每个线程使用一个独立物理核的一个硬件线程。四个通道分别使用节点对 0/1、2/3、4/5、6/7。每个通道给 16 线程分配首个插槽的 16 个核，给 32 线程分配两个插槽各 16 个核。拓扑不同时需相应调整 [matrix.py](../safe-update-index/matrix.py) 和 [check_trace.py](../safe-update-index/check_trace.py) 的核号。脚本使用 `OMP_PROC_BIND=true`、`OMP_DYNAMIC=FALSE` 和显式 `GOMP_CPU_AFFINITY`。每个输入的 8 种配置在同一通道串行执行，交替版本、算法和线程数的顺序。上轮历史耗时仅用于在通道间分配文件，不传给搜索程序。未锁频。

```bash
python3 "$balance/run.py" "$WORK" "$before" "$release" "$scratch/paired" --cost
python3 "$study/analyze.py" "$scratch/report" --export "$scratch/paired"
OPENBLAS_NUM_THREADS=1 python3 "$study/static.py" "$WORK" \
    "$scratch/report/trials.csv" "$scratch/report/static.csv" --workers 4
```

每条记录对应新进程。恢复图和准备查询在增量计时之外，计时从构造执行器开始，直到 Safe Update 返回。6 秒限制作用于增量阶段。计时用例关闭 trace 和图验证。单独的前缀检查在每个数据集和查询规模上抽取一个有相关更新的文件，运行前 4,096 条物理更新，开启物理图校验并对照既有逐条 trace 的 SHA-256。合成测试另覆盖截断、去重和多分区。

统计脚本使用 Python 3.10 以上的标准库。直接执行 `python3 docs/safe-update-cost/analyze.py` 可从提交的 trials.csv 重建汇总。脚本要求每个配置都有唯一记录，核对成功执行的处理条数、匹配数、变化次数、累计回绕次数、触顶次数和最终边数，并与历史成功答案交叉检查。超时没有答案和阶段计时。以相同算法、两个版本和两个线程数全部完成的文件计算时间比。阶段表是相同文件的时间之和，除 wall 为秒，其余时间字段均为毫秒。write 是未与搜索重叠的写图时间，span_ms 是写图完整跨度。

静态检查需要 NumPy，本次使用 1.26.4。它读取 LSBench 的初始图与完整插入流，以独立的数组运算在两个静态图上消去叶节点，通过容斥处理同一数据顶点不能重复使用的约束。计数可能超出 64 位，因此在可能溢出前提升为 Python 整数。这个检查只适用于未触发逐更新截断的简单查询，核对最终增量，不验证每一条中间更新。验证公式为
`final - initial = pos + wraps * 2^64`。
