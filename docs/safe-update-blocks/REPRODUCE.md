# 复现四图测量

[实验结果](README.md) · [上一版实验](../safe-update-budget/README.md)

## 本地核对已提交结果

在仓库根目录执行。复算只需要 Python 3，不读取原始数据集。分析脚本按查询文件散列、算法、线程数、节点、二进制、实际应用的更新数和匹配计数做配对。原始记录里 `tf` 代表 TurboFlux，四种算法都使用 `safe_parallel` 和 `PCSM_SAFE_DCS=cost`。

```bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
d="$PWD/docs/safe-update-blocks"
tmp=$(mktemp -d)
cp "$d/"{trials,identities,repeat-trials,ablation-trials,loss-trials,residual,reasons,space-trials,revisit-trials,labels,static,uncapped,trace}.csv "$tmp/"
cp "$d/binaries.sha256" "$tmp/"
python3 "$d/study.py" --out "$tmp"
python3 "$d/study.py" --out "$tmp" --repeat
python3 "$d/cohorts.py" "$tmp"
python3 "$d/tables.py" "$tmp"
cmp "$tmp/SIZES.md" "$d/SIZES.md"
python3 "$d/ablate.py" "$tmp"
python3 "$d/revisit.py" "$tmp"
python3 "$d/space.py" "$tmp"
python3 "$d/follow.py" "$tmp" losses
python3 "$d/follow.py" "$tmp" residual
python3 "$d/rejections.py" "$tmp"
python3 "$d/audit.py" "$tmp"
for name in coverage matched scaling transitions limits kernels controls decisions tails plans repeat ablation space cohorts revisit losses; do
    cmp "$tmp/$name.csv" "$d/$name.csv"
done
```

## 构建

实测使用八路 [Xeon Platinum 8160](../safe-update-cross/cpu.txt)，GNU/Linux，GCC 12，OpenMP，oneTBB，CMake，Python 3，NumPy 和 SciPy。按[数据准备](../safe-update-cross/REPRODUCE.md)生成可信输入缓存，令 `WORK` 指向包含 `data/`、`exp/` 和清单的绝对路径。以下命令从仓库根目录开始，后半部分进入空的临时目录。需要 Git 历史。

```bash
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
d="$PWD/docs/safe-update-blocks"
budget="$PWD/docs/safe-update-budget"
rings="$PWD/docs/safe-update-rings"
idx="$PWD/docs/safe-update-index"
cross="$PWD/docs/safe-update-cross"
sha256sum -c "$d/source.sha256"
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"
scratch=$(mktemp -d)
for rev in aec928a 044ebe6; do
    mkdir "$scratch/$rev"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$scratch/$rev"
    root="$scratch/$rev/ParaCOSM/CSM"
    build="$scratch/$rev/cpu"
    cmake -G 'Unix Makefiles' -S "$root" -B "$build" \
       -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$build" --target csm -j8
    exe=release
    if [ "$rev" = aec928a ]; then exe=before; fi
    bash "$idx/build.sh" "$root" "$build" "$scratch/$exe" -DINDEXED_SAFE -DSAFE_PROFILES
done
cmake --build "$build" --target check-safe-update -j8
OMP_WAIT_POLICY=PASSIVE python3 "$root/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 cost
OMP_WAIT_POLICY=PASSIVE python3 "$root/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 bits
cd "$scratch"
mkdir out
bash "$rings/uncapped.sh" "$root" "$scratch"
bash "$d/ablate.sh" "$root" "$scratch"
bash "$d/space.sh" "$root" "$scratch"
sha256sum before release unshared uncapped space > out/binaries.sha256
python3 "$budget/identities.py" "$WORK" out/identities.csv
```

[源码清单](source.sha256)锁定实测的内核、测试和驱动。[程序摘要](binaries.sha256)中的 `before` 复用上一轮的实测二进制，`release` 来自独立 Release 目录。新环境的编译产物可能随工具链和路径变化。脚本刻意要求 `before` 与历史二进制摘要一致。若不同，可先完整跑两个构建的四算法原始数据，在新的基线目录中独立配对分析，不能混用历史的两个算法。

## 全流、复测和校验

```bash
python3 "$rings/sweep.py" "$WORK" before ref --baseline
python3 "$rings/sweep.py" "$WORK" release work --after ref
python3 "$d/study.py" --raw . --out out
python3 "$d/study.py" --raw . --out out --repeat --data "$WORK"
python3 "$d/cohorts.py" out
python3 "$d/tables.py" out
python3 "$d/revisit.py" out --data "$WORK" --root .
python3 "$d/ablate.py" out --data "$WORK" --root .
python3 "$d/space.py" out --data "$WORK" --root .
python3 "$d/space.py" out
for experiment in losses residual; do
    python3 "$d/follow.py" out "$experiment" --data "$WORK" --root .
    python3 "$d/follow.py" out "$experiment"
done
python3 "$d/rejections.py" out --compile "$root" "$build" "$scratch/release.o" --data "$WORK"
sha256sum explain-plan >> out/binaries.sha256
python3 "$rings/prefix_check.py" "$WORK" release out/trace.csv
export OPENBLAS_NUM_THREADS=1
(ulimit -v 15000000
 OMP_NUM_THREADS=1 python3 "$d/endpoints.py" "$WORK" out/trials.csv out/static.csv --workers 6 --resume)
OMP_NUM_THREADS=1 python3 "$budget/label_check.py" "$WORK" out/trials.csv out/labels.csv
python3 "$d/audit.py" out --data "$WORK" --trace uncapped
python3 "$d/audit.py" out
```

- [全流驱动](../safe-update-rings/sweep.py)用四条独立队列，分别占用 0/1、2/3、4/5、6/7 号节点。16 线程绑定首节点的 16 个物理核，32 线程各用两节点的 16 核。固定同一查询的队列，轮换算法和线程次序。基线跑 TurboFlux 和 SymBi，NewSP 与 CaLiG 读[历史记录](../safe-update-budget/trials.csv)的 `work` 行。每条队列等本队列基线完成再开始测新版本。
- 每次启动单独进程。增量计时限 6 秒。超时保留原状。另记进程墙钟 `wall`，含缓存装入和启动。初始化、搜索、写图有重叠，不能直接相加。累计比用共同完成的配置先分别求和再相除。扩展比以 16 线程为分子。跨版本比以旧版为分子。覆盖率单独报告，防止新增的慢查询改变分母。
- [交替复测](../safe-update-budget/repeat.py)在各数据集和查询规模内按历史四算法两档时间之和取 50% 和 90% 位置，先限定历史八次均成功。两版交替，各做三轮，按每个配置的中位数配对。该样本评估共同完成的查询，无法估计超时率。
- [机制对照](ablate.py)取所有在主测中使用共享边界或三端点索引的文件，固定 TurboFlux 和 18 秒上限，交替三轮。对照版关闭边界共享和初始图位置列表，保留三端点分解、键表及其他选项。只在两版、两档、三轮全部成功时比较中位数。诊断、前缀和机制对照用各节点剩下的 8 个物理核。机制对照的 16 线程跨两节点，32 线程跨四节点。部分任务与主测或复测并发，仍然共享缓存和内存带宽。
- [初始化复测](revisit.py)覆盖 LiveJournal 中两版都成功且初始化时间绝对差超过 100 毫秒的全部配置。保留主测的节点和核映射，换序交替三轮，每次限 12 秒。在主测和分层复测结束后运行。筛选依赖主测结果，只用于解释异常值。
- [工作区对照](space.py)只用上一版 32 线程 TurboFlux 超时的 LSBench 9v、10v 文件，诊断副本比较 64 MiB 和 2 GiB 消元工作区。每档线程、每个预算各一次，轮换次序。两档都保留其他所有内存上限。超时不填估计内存，峰值统计只含完成项。
- [超时诊断](follow.py)另用 24 秒。对主测试中由成功变为超时的配置，两版交替五轮。对 LSBench 9v 和 10v 中新版 32 线程仍超时的 TurboFlux 文件，单独重跑一轮。诊断不更改主测试状态。[退出位置](rejections.py)使用单独副本，在源码清单确认后记录规划失败分支，在回放前退出。最终采用了分解的查询仍可能先拒绝过其他计划。
- [端点校验](endpoints.py)可以提前读取 `work/`，完整测量后用 CSV 和 `--resume` 重查已完成行。独立算法在初始图和最终图上求精确计数，用两者差值核对增量。遇到三顶点覆盖时，在 [wide.py](wide.py) 中对稀疏坐标排序、分段求和后相交。计数触顶的文件和使用新路径的文件另用诊断副本导出逐更新 128 位差分，对比 16、32 线程摘要、截断前后总和、发生变化和触顶的更新数。诊断版不参与性能测量。
