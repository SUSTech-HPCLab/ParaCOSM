# 复现实验

## 准备数据和可执行文件

实测为 8 插槽 Xeon Platinum 8160、GNU C++ 12.4、CMake、OpenMP 和 oneTBB。[拓扑记录](../safe-update-cross/cpu.txt)说明处理器编号。Python 3.10 以上可运行评测和汇总脚本，任意精度静态核对另需 NumPy，实测版本为 1.26.4。按[数据准备说明](../safe-update-cross/REPRODUCE.md)运行 setup，将本机可信缓存及查询、清单放在 `$WORK` 下。Orkut-R 使用已核对的删除序列的逆向插入。原始删除流不能直接用于本实验。

以下命令从包含历史记录的仓库根目录运行。旧版只增加[观测字段](metrics.patch)，包括每条更新的触顶数和累计回绕数。两个构建都保留原有的查询规划和 Safe Update 接口。

```bash
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
study="$PWD/docs/safe-update-balance"
index="$PWD/docs/safe-update-index"
cross="$PWD/docs/safe-update-cross"
scratch=$(mktemp -d)
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"

for rev in a66abce cc3dad0; do
    dir="$scratch/$rev"
    mkdir "$dir"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$dir"
    if [[ $rev == a66abce ]]; then
        patch -d "$dir" -p1 < "$study/metrics.patch"
    fi
    cmake -G 'Unix Makefiles' -S "$dir/ParaCOSM/CSM" -B "$dir/cpu" \
        -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$dir/cpu" --target csm -j12
    bash "$index/build.sh" "$dir/ParaCOSM/CSM" "$dir/cpu" "$dir/bench" -DINDEXED_SAFE
done
old="$scratch/a66abce/bench"
new="$scratch/cc3dad0/bench"
build="$scratch/cc3dad0/cpu"
cmake --build "$build" --target safe_update_invariants -j4
OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=32 ctest --test-dir "$build" --output-on-failure
OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=32 python3 ParaCOSM/CSM/scripts/check_auto_dcs.py "$build/bin/csm" 1000
```

[基准入口](../safe-update-index/bench.cpp)在计时前恢复图，每个配置使用独立新进程。旧版和新版都用同一入口替换原 CLI。二进制摘要用于区分本轮实际执行的构建。路径和编译工具链可能改变摘要。

## 测量

[run.py](run.py) 依次处理各个 rank，用上轮同输入的进程耗时给四条通道分配任务。历史时间只决定测试在哪个插槽对上执行。每个输入的八个配置分配在同一通道，交替执行线程数、版本和算法。使用 `OMP_DYNAMIC=FALSE`、`OMP_PROC_BIND=true` 和 `GOMP_CPU_AFFINITY`。每个插槽使用前 16 个物理核的一个硬件线程。16 线程占单插槽，32 线程在两个插槽上各用 16 核。若机器的拓扑不同，需相应修改 [matrix.py](../safe-update-index/matrix.py) 和 [check_trace.py](../safe-update-index/check_trace.py) 中的 CPU 编号。核对任务与计时任务分开运行，使用预留核，仍共享内存带宽。没有锁频。

```bash
out="$scratch/results"
mkdir "$out"
python3 "$study/run.py" "$WORK" "$old" "$new" "$scratch/trials"
python3 "$study/results.py" "$out" --export "$scratch/trials"
python3 "$study/chart.py" "$out"
python3 "$study/prefixes.py" "$WORK" "$new" "$out/prefixes.csv"
python3 "$study/exact.py" "$WORK" LS "$out/trials.csv" "$out/exact.csv"
python3 "$study/repeats.py" "$out" --data "$WORK" --runs "$scratch/repeats" --before "$old" --after "$new"
```

可在原有输入和可执行文件不变时重复第一条测量命令，已完成的 JSON 会按元数据核对后复用。用 `results.py "$out" --export "$scratch/trials" --partial` 检查在途结果，仅汇总八个配置均已返回的文件。最终验收必须去掉 `--partial`。

## 口径

* `input` 是完整插入流长度，`edges` 是已处理的位置数，`applied` 和 `jobs` 分别是相关写入数和搜索工作项数。结束时 `final` 应等于初始边数加相关写入数。`changed` 只统计匹配数量发生变化的插入。`pos` 与 `neg` 保留原生宽度。`wraps` 记录累加进位，`at_cap` 记录已达到单次上限的次数。
* `wall` 是含进程启动和图恢复的秒数。其他时间字段单位为毫秒。`prep` 是匹配器构造和准备时间。`ms` 从构造 InterExecutor 到 SafeUpdates 返回，是本文的增量时间。6 秒闹钟在进入该计时区间前设置。超时保留在分母和完成率中，不参与耗时比。
* `init` 包含所选的 `dcs_ms` 和新辅助结构 `aux_ms`。`search` 到最后一个有任务线程完成自己的队列为止。`write` 是 `pipeline - search`，实际写图还有与搜索重叠的部分，完整写入区间见 `span_ms`。`tail` 是最后顺序合并结果的部分。总耗时还包括校验输入、资源释放等成本。各线程完成时刻差见 `lag_ms` 与 `mean_lag_ms`，协助其他线程的工作也可能发生在这些间隔内。
* `columns` 记录配置，`strategy` 记录实际是否构建额外位图。`factored`、`arms`、`tiny_roles`、`hot_keys`、`weighted` 和 `priority` 分别记录树分解、两跳计数槽数、小候选域角色数、交集键数、是否加权及是否调整领取顺序。超时记录可能没有输出这些字段。
* `summary.csv` 与 `stages.csv` 按同算法下两版本和两线程数都完成的文件比较。`summary.csv` 的时间是总和，`stages.csv` 是每个文件平均值。`scaling.csv` 另列每个版本独立的线程配对。`size=0` 表示合并规模。`active` 为简单连通且至少一次相关写入，`evaluation` 是其中 rank 10–99，`pilot` 是 rank 0–9。`normalized` 是解析器归并重复边的输入，`inactive` 是无相关写入的简单连通输入。
* `repeats.py` 复测上轮回退，并为每个数据集和算法选择主实验中绝对耗时增加最多的 32 线程版本回退和扩展回退。只选耗时增加的文件，重叠项去重。每个配置三轮全部完成才给中位数。GraphFlow 只复测上轮记录。补测单列，不改变主实验。

## 仅复算已发布表格

```bash
scratch=$(mktemp -d)
study=docs/safe-update-balance
cp "$study"/{trials,repeats}.csv "$scratch/"
python3 -B "$study/results.py" "$scratch"
python3 -B "$study/repeats.py" "$scratch"
python3 -B "$study/chart.py" "$scratch"
for file in summary.csv stages.csv scaling.csv transitions.csv counter.csv pairs.csv medians.csv speedups.svg; do
    cmp "$scratch/$file" "$study/$file"
done
```
