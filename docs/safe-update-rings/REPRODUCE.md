# 复现带环商图和分区实验

从有完整提交记录的仓库根目录运行。需要 Linux、GNU C++ 12、OpenMP、oneTBB、CMake、Python 3、NumPy 和 SciPy。使用与[上轮](../safe-update-cost/REPRODUCE.md)相同的本地数据。按[准备步骤](../safe-update-cross/REPRODUCE.md)得到可信缓存，将 `WORK` 指向包含 `exp/`、`data/` 和两份清单的目录。原始图不放进 Git。

## 编译

```bash
set -euo pipefail
ulimit -c 0
export PYTHONDONTWRITEBYTECODE=1
study="$PWD/docs/safe-update-rings"
cross="$PWD/docs/safe-update-cross"
index="$PWD/docs/safe-update-index"
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"
scratch=$(mktemp -d)
for rev in b6f6c34 b50089c; do
    src="$scratch/$rev"
    mkdir "$src"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$src"
    root="$src/ParaCOSM/CSM"
    cmake -G 'Unix Makefiles' -S "$root" -B "$src/cpu" \
        -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$src/cpu" --target csm -j10
    opts=(-DINDEXED_SAFE)
    if [[ "$rev" = b50089c ]]; then opts+=(-DSAFE_PROFILES); fi
    bash "$index/build.sh" "$root" "$src/cpu" "$src/bench" "${opts[@]}"
done
before="$scratch/b6f6c34/bench"
release="$scratch/b50089c/bench"
build="$scratch/b50089c/cpu"
bash "$study/single.sh" "$root" "$scratch"
bash "$study/uncapped.sh" "$root" "$scratch"
bash "$study/single.sh" "$root" "$scratch" coarse
bash "$study/single.sh" "$root" "$scratch" tail
cmake --build "$build" --target safe_update_invariants -j8
sha256sum "$before" "$release" "$build/bin/csm" "$scratch/single"
```

[二进制摘要](binaries.sha256)按旧版、候选版、候选版 CLI 和关闭内部分区的对照版排列。实测旧版复用上轮已编译文件，候选版清空构建目录后重编。[修改文件摘要](source.sha256)来自 `b50089c` 相对 `b6f6c34` 的源代码与测试。构建路径或编译器变化会影响二进制摘要。[单分区脚本](single.sh)在单独拷贝中仅把两处回放分区数改成 1，保留候选列、叶子预处理与不同绑定和容斥项之间的并行。

## 运行

[测试机](../safe-update-cross/cpu.txt)有八颗 Xeon Platinum 8160。测量进程分四条队列，分别绑定 NUMA 节点 0/1、2/3、4/5、6/7。16 线程用首节点的 16 个物理核，32 线程用两个节点各 16 个物理核。禁用动态线程数，绑定每个线程。每个文件的所有主测量均在同一对节点上串行执行。分配文件时读取上轮总耗时以均衡四条队列，运行时策略看不到这些数据。其他拓扑需要调整 [matrix.py](../safe-update-index/matrix.py) 与 [check_trace.py](../safe-update-index/check_trace.py) 的核号。

```bash
out="$scratch/out"
mkdir "$out"
export OMP_WAIT_POLICY=PASSIVE
ctest --test-dir "$build" --output-on-failure -L safe_update
for policy in cost bits; do
    python3 "$root/scripts/check_auto_dcs.py" "$build/bin/csm" 1000 "$policy"
done
python3 "$study/prefix_check.py" "$WORK" "$release" "$out/trace.csv"
python3 "$study/sweep.py" "$WORK" "$before" "$scratch/ref" --baseline &
pid=$!
python3 "$study/sweep.py" "$WORK" "$release" "$scratch/work" --after "$scratch/ref"
wait "$pid"
python3 "$study/summarize.py" "$out" --raw "$scratch"
python3 "$study/profiles.py" "$WORK" "$release" "$scratch/control"
python3 "$study/summarize.py" "$out" --raw "$scratch/control" --control
python3 "$study/paired.py" "$out" --raw "$scratch/paired" \
    --run "$WORK" "$before" "$scratch/single" "$release"
python3 "$study/recheck.py" "$out" --raw "$scratch/rechecked" \
    --run "$WORK" "$before" "$release"
python3 "$study/granularity.py" "$out" --raw "$scratch/caps" \
    --run "$WORK" "$release" "$scratch/coarse"
python3 "$study/recheck.py" "$out" --diagnostic --raw "$scratch/tail-trials" \
    --run "$WORK" "$before" "$release"
python3 "$study/paired.py" "$out" --quotients --raw "$scratch/wider" \
    --run "$WORK" "$before" "$scratch/single" "$release"
python3 "$study/tail.py" "$out" --raw "$scratch/factors" --inputs "$WORK" "$scratch/tail"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 "$study/oracle.py" \
    "$WORK" "$out/trials.csv" "$out/static.csv" --workers 6 --all
python3 "$study/uncapped.py" "$WORK" "$scratch/uncapped" "$out/trials.csv" "$out"
python3 "$study/tables.py" "$out"
```

主实验按文件轮换引擎和线程顺序，每个配置启动一次全新进程。每条队列先跑完旧版再跑候选版，两个版本没有逐文件交替。未锁频，编译、回归或静态核对可使用其余物理核，共享内存带宽会产生噪声。补测交替执行，先完成主实验再开始补测。矩阵脚本会清除继承的 `OMP_*`、`GOMP_*` 和 `PCSM_*` 环境变量并显式配置。

实测静态检查分批读取 `work/` 下已完成的 JSON，后续以 `--resume` 补齐，最后对完整表检查覆盖范围。复现时可以一次性从 `trials.csv` 计算。`oracle.py` 使用 Linux 的 fork 共享只读输入，内存不足时可减少进程数。勿对不同输入沿用旧结果目录。

## 仅从归档 CSV 重算

```bash
study="$PWD/docs/safe-update-rings"
out=$(mktemp -d)
cp "$study"/{trials,paired-trials,profile-trials,trace,static,uncapped,recheck,granularity-trials,tail-check,quotient-control-trials,tail-factors}.csv "$out/"
python3 -B "$study/summarize.py" "$out"
python3 -B "$study/summarize.py" "$out" --control
python3 -B "$study/paired.py" "$out"
python3 -B "$study/paired.py" "$out" --quotients
python3 -B "$study/recheck.py" "$out"
python3 -B "$study/recheck.py" "$out" --diagnostic
python3 -B "$study/granularity.py" "$out"
python3 -B "$study/tail.py" "$out"
python3 -B "$study/tables.py" "$out"
for f in "$out"/*; do cmp "$f" "$study/$(basename "$f")"; done
```

汇总脚本使用 Python 断言检查每个文件的配置集合、二进制一致性、结果签名、有效更新数及图大小，运行时请保留断言。`--partial` 只用于检查进行中的实验，不能生成正式汇总。
