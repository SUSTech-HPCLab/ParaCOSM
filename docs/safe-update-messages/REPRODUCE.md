# 复现 8v 全流实验

先在仓库根目录检查已提交结果。这里使用 Python 3.9 或更高版本，关闭 `-O`，以便执行审计中的断言。离线检查无需图数据。

```bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 PYTHONOPTIMIZE=0
d="$PWD/docs/safe-update-messages"
tmp=$(mktemp -d)
cp "$d/"{trials,traces,endpoints,prefixes}.csv "$tmp/"
python3 "$d/audit.py" "$tmp"
for table in paired times_8v large timeouts scaling; do
    cmp "$tmp/$table.csv" "$d/$table.csv"
done
(cd "$tmp" && python3 "$d/viewer.py")
```

`8v.html` 可离线筛选数据集、算法、原清单编号、上轮超时和各阶段耗时。完整匹配数应当按十进制文本或 Python 整数读取，电子表格默认的浮点数会损失精度。

## 从原始输入重新运行

实测环境为[八路 Xeon Platinum 8160](../safe-update-cross/cpu.txt)、GNU/Linux、GCC 12、OpenMP、oneTBB、CMake、Python、NumPy 和 SciPy。按[数据准备](../safe-update-cross/REPRODUCE.md)构建缓存，将 `WORK` 指向包含 `data/` 和 `exp/` 的绝对路径。沿用上面的 shell 变量。

```bash
ulimit -c 0
root="$PWD/ParaCOSM/CSM"
cross="$PWD/docs/safe-update-cross"
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmake -S "$root" -B "$tmp/build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$tmp/build" --target csm -j12
bash docs/safe-update-index/build.sh "$root" "$tmp/build" "$tmp/final" -DINDEXED_SAFE -DSAFE_PROFILES
export OMP_WAIT_POLICY=PASSIVE
cmake --build "$tmp/build" --target check-safe-update -j6
for mode in cost bits; do
    python3 "$root/scripts/check_auto_dcs.py" "$tmp/build/bin/csm" 1000 "$mode"
done
```

在该机器上，相邻的偶数、奇数 CPU 是同一物理核的两个硬件线程。以下 `pair` 只适用于这种编号。换机器时依据 `lscpu -e=CPU,CORE,SOCKET,NODE` 修改编号与 `run.py`、`audit.py` 里的拓扑检查。运行脚本会清除继承的 OpenMP 和 ParaCOSM 环境变量，再按每项参数重新绑定。

```bash
pair() {
    python3 -c 'import sys; print(",".join(str(48*int(n)+2*i+1) for n in sys.argv[1:] for i in range(16)))' "$@"
}
out="$tmp/new"
mkdir -p "$out"
OPENBLAS_NUM_THREADS=1 python3 "$d/endpoints_check.py" "$WORK" "$out/endpoints.csv"
python3 "$d/verify_traces.py" "$tmp/final" "$WORK" "$out/traces.csv" --cpus "$(pair 0 2)"
OPENBLAS_NUM_THREADS=1 python3 "$d/prefixes.py" "$tmp/final" "$WORK" "$out" --cpus "$(pair 0 2)"
```

独立校验在计时前单独执行。`endpoints_check.py` 从初始图和完整插入后的图分别求静态单射计数，在大覆盖集上复用[稀疏静态连接](../safe-update-blocks/wide.py)。`verify_traces.py` 使用 TurboFlux、`PCSM_SAFE_VERIFY=1` 和完整跟踪，检查提交后的物理图及逐次增量。对比 16、32 线程跟踪文件的 SHA-256。每项增量另存为 16 字节小端无符号数再计算摘要，与[已有无截断结果](../safe-update-blocks/uncapped.csv)交叉验证。

`prefixes.py` 再执行 16 线程跟踪并核对原摘要。在原始流的四分之一、二分之一和四分之三处，直接将此前插入加入基础边集合。各前缀上的静态计数减去初始值，应等于跟踪文件在相同原始位置的累计值。

## 测量

正式矩阵运行 3 条队列。每条队列按清单文件和算法分配两档线程，每一对都在同一组插槽上执行。每个插槽使用前 16 个不同物理核上的奇数逻辑核。插槽组合为 0/1、4/5、6/7，NUMA 距离均为 21。由于其他任务占用偶数逻辑核，这组结果包含 SMT 干扰。每项保存 `/proc/stat` 计时差分及进程 CPU 用量，`smt_s` 是同物理核另一逻辑线程上的 CPU 秒之和，`other_est_s` 是所选逻辑核的忙碌时间减去进程 CPU 秒，可因采样误差略为负值。两者覆盖整个进程。最初在 4/5 偶数核试跑时遇到同逻辑核争用，停掉队列后重新测量整个矩阵。那两条试跑记录未计入正式结果。

```bash
python3 "$d/run.py" "$WORK" "$tmp/final" "$out/results" --lane 0 --lanes 3 --cpus "$(pair 0 1)" >"$out/lane0.log" 2>&1 &
pid0=$!
python3 "$d/run.py" "$WORK" "$tmp/final" "$out/results" --lane 1 --lanes 3 --cpus "$(pair 4 5)" >"$out/lane1.log" 2>&1 &
pid1=$!
python3 "$d/run.py" "$WORK" "$tmp/final" "$out/results" --lane 2 --lanes 3 --cpus "$(pair 6 7)" >"$out/lane2.log" 2>&1 &
pid2=$!
wait "$pid0"
wait "$pid1"
wait "$pid2"
python3 "$d/audit.py" "$out" --raw "$out/results"
(cd "$out" && python3 "$d/viewer.py")
```

每个配置启动独立进程，完整执行插入流，`limit=0`。沿用上轮口径，输出 `READY` 后开启 1,800 秒闹钟。进程外层的 1,920 秒保护覆盖装载、准备和退出，保护触发计为错误。每个文件、算法的 16 和 32 线程相邻执行，按清单和算法交替先后。原先超时的文件排在前面，程序仅收到图路径和统一参数。每次写入独立 JSON 后原子改名。以相同参数重启会核对已有记录的二进制、输入、绑核和配置，跳过已完成项。切换二进制或核组时用新的输出目录。

`before.csv` 摘自 [603c36a](https://github.com/SUSTech-HPCLab/ParaCOSM/tree/603c36ab31499a5fd70f51e0d52088cbb1bf2b66) 的上轮 3,200 项记录。历史二进制和本次二进制的 SHA-256 分别保存在两份逐项表中。复测历史版本时单独检出对应提交的 CSM 和基准入口。编译器、库与路径变化可能导致二进制摘要不同。

## 相同绑核复测

将上次实验归档的可执行文件路径存入 `OLD`。用于正式比较的旧程序摘要是 `6af08e37305d8fc014a70f0497641401852c4ec4374c4c3f2c1afd916709140c`。新程序为 `b56ab1bf84dd27766d7007f95c12df689a73fb22d67a93fd7289929cbaf4ace3`。脚本核对二进制与对应的逐项表。重新构建旧版时，如摘要变化，需先用该构建重新生成对应的历史输入表，或仅复核已归档的表。当前测量值不应改写为其他构建的结果。

```bash
python3 "$d/confirm.py" "$out" --raw "$out/repeat" --data "$WORK" \
    --exe "$tmp/final" --old "$OLD" --cpus "$(pair 7 6)" --rounds 3
python3 "$d/confirm.py" "$out" --raw "$out/sample" --data "$WORK" \
    --exe "$tmp/final" --old "$OLD" --cpus "$(pair 1 0)" --rounds 2 --sample
```

- 三轮重点复测在插槽 7/6 运行。旧版已触发 30 分钟上限的输入只复测新版。对两版本都成功、切片数改变的输入交替运行两个版本。共 216 条。轮次从 0 开始。
- 两轮跨数据集对照在插槽 1/0 运行。从每个数据集的简单、连通、有相关更新且旧版 8 个配置都完成的文件中，按旧版 8 项累计耗时排序，平局按清单编号。对每个十分位段取中点秩，即从零开始的 `floor((2d + 1) * n / 20)`，其中 `d` 为 0 到 9。每个数据集取 10 份。乘以四种算法、两档线程、两个版本和两轮，共 1,280 条。
- 每个查询、算法和线程配置的两个版本相邻执行。轮次之间反转版本顺序和线程顺序。同核负载仍可能变化。每项先取跨轮中位数，两轮时即均值，再对四种算法等权平均。加速比用这些平均值相除。复测与全量矩阵互不替代。
- 脱离服务器复核时，将 `repeat.csv` 与 `sample.csv` 复制到上文离线检查目录 `$tmp`，然后执行以下命令。

```bash
cp "$d/"{repeat,sample}.csv "$tmp/"
python3 "$d/confirm.py" "$tmp"
python3 "$d/confirm.py" "$tmp" --sample
cmp "$tmp/confirm.csv" "$d/confirm.csv"
cmp "$tmp/sample_means.csv" "$d/sample_means.csv"
```
