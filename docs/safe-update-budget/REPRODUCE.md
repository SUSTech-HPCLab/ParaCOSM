# 复现全流测量、策略对照与计数验证

[主报告](README.md) · [方法和边界](METHOD.md)

在仓库根目录，用 GNU/Linux、GCC 12、OpenMP、oneTBB、CMake、Python 3、NumPy 和 SciPy。保留 Git 历史。参照[数据准备](../safe-update-cross/REPRODUCE.md)生成可信二进制缓存。将 `WORK` 指向包含 `data/`、`exp/`、`catalog.csv` 和 `eligibility.csv` 的绝对路径。

## 构建与输入检查

```bash
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
here="$PWD/docs/safe-update-budget"
rings="$PWD/docs/safe-update-rings"
cross="$PWD/docs/safe-update-cross"
index="$PWD/docs/safe-update-index"
sha256sum -c "$here/source.sha256"
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"

scratch=$(mktemp -d)
out="$scratch/out"
mkdir "$out"
for rev in 1196481 2e2c7d4; do
    src="$scratch/$rev"
    mkdir "$src"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$src"
    root="$src/ParaCOSM/CSM"
    build="$src/cpu"
    cmake -G 'Unix Makefiles' -S "$root" -B "$build" \
        -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$build" --target csm -j10
    name=before
    if [[ "$rev" = 2e2c7d4 ]]; then name=release; fi
    bash "$index/build.sh" "$root" "$build" "$scratch/$name" -DINDEXED_SAFE -DSAFE_PROFILES
done
cmake --build "$build" --target safe_update_invariants -j8
for variant in manual alternating automatic; do
    bash "$here/control.sh" "$root" "$build" "$scratch/release.o" "$scratch/$variant"
done
bash "$rings/uncapped.sh" "$root" "$scratch"
cd "$scratch"
ln -s "$build" final
sha256sum before release final/bin/csm automatic manual alternating uncapped > "$out/binaries.sha256"
python3 "$here/identities.py" "$WORK" "$out/identities.csv"
```

[源码清单](source.sha256)含 Safe Update 内核、测试和基准入口。[二进制清单](binaries.sha256)是实测构建。正式版用独立 Release 目录，最后一次修改后重编受影响目标。旧版复用上轮同源码的二进制。构建路径与工具链可能改变摘要，`analyze.py` 要求旧二进制和历史数据完全相同。不同环境重测请保留新摘要，单独建立本机基线，勿将新结果冒充原始对照。

## 固定线程、队列和全流

沿用[八路 Xeon Platinum 8160 机器](../safe-update-cross/cpu.txt)和[驱动](../safe-update-index/matrix.py)。主队列依次使用节点 0/1、2/3、4/5、6/7。每个节点用前 16 个物理核，16 线程在首个节点，32 线程跨两个节点。设置线程绑定并关闭动态线程数。同一文件的主测量在同一对节点串行执行。其他拓扑需要修改绑定。专门的机制对照在每节点余下 8 个物理核运行，16 线程跨两节点、32 线程跨四节点。部分回归和对照与主实验同时运行，物理核不重叠，仍共享缓存和内存带宽。

```bash
python3 "$rings/sweep.py" "$WORK" before ref --baseline
python3 "$rings/sweep.py" "$WORK" release work --after ref
python3 "$here/analyze.py" --raw . --out "$out"
python3 "$here/diagnostics.py" "$out"
python3 "$here/repeat.py" "$out" --data "$WORK" --root .
python3 "$here/slices.py" --data "$WORK" --root . --out "$out"
python3 "$here/orders.py" "$out" --data "$WORK" --root .
python3 "$here/losses.py" "$out" --data "$WORK" --root .
python3 "$here/losses.py" "$out"
python3 "$here/residual.py" "$out" --data "$WORK" --root .
python3 "$here/residual.py" "$out"
python3 "$here/reasons.py" "$out" --compile "$root" "$build" "$scratch/release.o" --data "$WORK"
```

每轮使用独立目录。不要把中途修改前的 JSON 与最终构建混合。第一次探索在 128 个完整文件后停止，新版从空目录重跑。正式数据如下。

* [主测量](trials.csv)包含本轮实测 19,092 行。旧版 NewSP 和 CaLiG 的 6,364 行从[上轮](../safe-update-rings/trials.csv)读取，取 `variant=work`。按文件、算法、线程、图和二进制核验。计数不一致、崩溃或看门狗退出都会导致分析失败。
* [交替复测](repeat-trials.csv)只按历史两线程四算法均完成的累计时间分层。每组取排序位置 ⌊0.5n⌋ 和 ⌊0.9n⌋，从零开始计数。40 个文件两版各三轮。按三轮中位数配对，再计算累计比。
* [分区对照](slice-trials.csv)使用上轮 TurboFlux 32 线程最大分区数大于 1 的所有森林输入，交替三轮，单次限制 10 秒。manual 跳过边际收益判断，保留原有上界与其他调度。automatic 启用判断。节点从 4 开始。
* [顺序对照](order-trials.csv)选择上轮 LiveJournal 32 线程至少有一个完成、但部分算法超时或四算法搜索均超过 4 秒的 cyclic 文件。四算法交替三轮，单次限制 12 秒，节点从 0 开始。alternating 恢复按不同更新交替试跑，其余计划保持相同。该对照与 6 秒主测分开统计。
* [新增超时复测](loss-trials.csv)按主测发生的完成转超时选入，保留原算法和线程数。两个版本各五轮交替，单次限制 24 秒，从节点 0 的余下物理核开始绑定。若五次没有全部完成则不计算中位数。
* [剩余慢查询](residual.csv)对新版 TurboFlux 32 线程仍然超时的 LSBench 9v、10v 分别延长到 24 秒，固定从节点 4 开始使用备用物理核。用 GNU `stdbuf -oL` 输出初始化末尾的计划行。该行只表明进入了流水线前的最后一步，不能把诊断时限全部算作纯搜索时间。没有独立答案的完成项只作定位。
* [规划退出原因](reasons.csv)用独立编译的源码副本，在选定的拒绝位置插入诊断，进入流水线前退出。仅用于解释为何回退。行号对应本次源码，修改后应先重新核实。并行预算可能受调度顺序影响，单次诊断记录不能代表所有运行。

## 正确性

```bash
export OMP_WAIT_POLICY=PASSIVE
ctest --test-dir "$build" --output-on-failure -L safe_update
python3 "$root/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 cost
python3 "$root/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 bits
unset OMP_WAIT_POLICY
python3 "$rings/prefix_check.py" "$WORK" release "$out/trace.csv"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python3 "$rings/oracle.py" "$WORK" "$out/trials.csv" "$out/static.csv" --workers 6 --all
python3 "$here/label_check.py" "$WORK" "$out/trials.csv" "$out/labels.csv"
python3 "$rings/uncapped.py" "$WORK" uncapped "$out/trials.csv" "$out"
python3 "$here/verify.py" "$out"
```

独立端点计算可先读正在写入的 `work/` 目录，最后以完整的 CSV 再执行一次并加 `--resume` 核对已完成行。只在同一套输入和构建上复用中间结果。触顶检查单独编译，不纳入性能。

## 直接从仓库内的 CSV 复查

无需原始图。以下命令在临时目录中从已提交的原始记录重新生成汇总。

```bash
# 从仓库根目录运行
D="$PWD/docs/safe-update-budget"
tmp=$(mktemp -d)
cp "$D"/*.csv "$D/binaries.sha256" "$tmp/"
python3 -B "$D/analyze.py" --out "$tmp"
python3 -B "$D/diagnostics.py" "$tmp"
python3 -B "$D/repeat.py" "$tmp"
python3 -B "$D/slices.py" --out "$tmp"
python3 -B "$D/orders.py" "$tmp"
python3 -B "$D/losses.py" "$tmp"
python3 -B "$D/residual.py" "$tmp"
python3 -B "$D/reasons.py" "$tmp"
python3 -B "$D/verify.py" "$tmp"
python3 -B "$D/tables.py" "$tmp"
```
