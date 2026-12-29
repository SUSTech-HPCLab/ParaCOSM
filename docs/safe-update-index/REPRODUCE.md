# Reproducing the indexed Safe Update study

Use Linux, GNU Make, CMake, g++-12 with OpenMP, oneTBB, Python 3.10 or newer and the bundled Taskflow headers. The [protocol](PLAN.md) gives the populations, controls, timeout and threading rules. [CPU topology](../safe-update-cross/cpu.txt) is specific to the test machine. Edit the CPU selection in [matrix.py](matrix.py) on other machines.

## Inputs

Follow the [cross-dataset setup](../safe-update-cross/REPRODUCE.md) through its setup command. Keep its `data/`, `catalog.csv`, `eligibility.csv` and `exp/{AZ,LJ,LS,OK}.bin` under `$WORK`. The binary files are local, trusted, native-endian caches. Check the original [graph and stream hashes](../safe-update-cross/inputs.sha256). Orkut-R uses the inverse of the checked deletion sequence. Never feed the original deletion sequence to the insertion engine.

## Build and validate

Run from the repository root with a full Git history. The CLI tests run against the checkout. Only the matcher objects are used in benchmark trials. The harness replaces the CLI entry point to restore the input graph outside the incremental timer.

```bash
set -euo pipefail
ulimit -c 0
study="$PWD/docs/safe-update-index"
cross="$PWD/docs/safe-update-cross"
scratch=$(mktemp -d)
(cd "$WORK" && sha256sum -c "$cross/cache.sha256")
cmp "$WORK/catalog.csv" "$cross/catalog.csv"
cmp "$WORK/eligibility.csv" "$cross/eligibility.csv"

cmake -S ParaCOSM/CSM -B "$scratch/cli" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$scratch/cli" -j12
OMP_NUM_THREADS=32 OMP_WAIT_POLICY=PASSIVE ctest --test-dir "$scratch/cli" --output-on-failure
python3 "$study/native_check.py" "$scratch/cli/bin/csm"

for rev in db74e1e 8f9b36d; do
    src="$scratch/$rev"
    mkdir "$src"
    git archive "$rev" ParaCOSM/CSM | tar xf - -C "$src"
    cmake -G 'Unix Makefiles' -S "$src/ParaCOSM/CSM" -B "$src/build" \
        -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
    cmake --build "$src/build" --target csm -j12
    flags=()
    if [[ $rev == 8f9b36d ]]; then flags+=(-DINDEXED_SAFE); fi
    bash "$study/build.sh" "$src/ParaCOSM/CSM" "$src/build" "$scratch/$rev.bin" "${flags[@]}"
done
```

The driver assumes CMake's Unix Makefiles CPU link line with an unquoted object list. Use build paths without whitespace. The source checkout, toolchain and build directory can affect binary hashes.

## Measure

```bash
cd "$scratch"
python3 "$study/matrix.py" "$WORK" 8f9b36d.bin main --full --algos tf,sb,gf
python3 "$study/matrix.py" "$WORK" 8f9b36d.bin after --mode batch3
python3 "$study/matrix.py" "$WORK" db74e1e.bin before --mode batch3
python3 "$study/report.py" --export "$scratch" --dest results --native before after
```

Each process restores one graph, uses a full update stream, and exits after the result. The 6-second timer starts after query preparation. The 126-second process watchdog also covers graph restoration and preparation. The main table excludes both kinds of failed runs from matched times. The optional `--resident` pilot uses a shared initial graph and fork. Its write costs and timings must be kept separate. A partially written file is replaced atomically. Reusing a run directory requires matching query and executable hashes and settings.

## Read the tables

- `tf`, `sb`, `gf` mean TurboFlux, SymBi and GraphFlow. The parallel executor uses OpenMP throughout. `tf` does not select Taskflow.
- `main.csv`, `before.csv` and `after.csv` store the records from the respective drivers. `prep` includes matcher construction. `ms` is the complete incremental interval. Timings are in milliseconds except for `wall` in seconds. `rss_kb` is process peak RSS in KiB. `dcs_ms` is part of `init`. The exposed write wait is `write`, the overlapped writer interval is `span_ms`. The complete interval includes validation and bookkeeping outside stage timers.
- `scaling.csv` uses the 16/32 intersection per matcher. `common.csv` fixes a single intersection across six configurations. The `speed` column divides summed 16-thread by summed 32-thread time. `inclusive` also includes preparation. Values greater than one favor 32 threads. Columns starting with `gf_over_engine` divide GraphFlow time by the indexed time for the same thread count.
- Scope `simple` includes all connected simple queries. `active` excludes queries with no relevant insertions. `evaluation` additionally excludes ranks 0–9. `normalized` covers files with repeated query edges handled by the loader.
- The `assessment` field distinguishes timeouts, process failure, disagreement, results without another completed control, and verified agreement. This is differential checking. The independent exhaustive tests give stronger evidence on small inputs. For the old SymBi implementation, a count can agree even when the graph was never updated. Inspect `count_check` separately.
- `stages.csv` gives per-file means on the same six-way intersection used by `common.csv` for the evaluation inputs. `regressions.csv` lists every active, simple 32-thread slowdown on an algorithm's own intersection. The `large` flag requires both an increase above 20% and a difference above 10 ms.
- `native.csv` compares the legacy binary, the corrected native mode and the frozen indexed mode on the preselected sample. `base_ok` and `new_ok` count validated completions. The timing denominator `n` is their intersection. The filtered native batches and the main matrix can assign a file to different socket pairs. Use these comparisons to estimate the magnitude of the difference. Avoid interpreting small timing differences as significant.

## Supplemental checks

Continue in the same scratch directory. The prefix and singleton runs check answers only. They are excluded from performance tables. The native prefix checks compare the original mutable DCS algorithm after repairs with the new shared prefix engine. The two trace jobs used separate socket pairs. For sequential reproduction use the commands below. For concurrent collection use `-` for the control argument to native_trace.py, then repeat with the real control and `--check-only`. Each trace records the input position and both cumulative counters for each applied insertion. The primary matrix does not enable tracing.

```bash
python3 -B "$study/confirm.py" "$WORK" 8f9b36d.bin results/assessed.csv results/confirm.csv
python3 -B "$study/check_trace.py" "$WORK" 8f9b36d.bin results/real-trace.csv
python3 -B "$study/native_trace.py" "$WORK" 8f9b36d.bin results/real-trace.csv results/native-trace.csv
python3 -B "$study/repeat.py" --dest results --run "$WORK" 8f9b36d.bin repeats
```

The matrix, recompilation, qualification and follow-up experiments used separate CPU sets where they overlapped. Frequency and memory bandwidth were shared. The singleton script uses spare cores from four sockets. The slowdown check uses the original socket pair and four new repetitions, alternating the order of thread counts. It selects cases from the supplied report, so timings on another machine can produce a different list.

## Candidate bitset experiment

This supplemental change stores the intermediate candidate columns as bitsets, initializes them together, filters by required edge types where supported, and iterates set bits. The published main run uses one byte per candidate column entry. The comparison alternates the version order and requires two successful repetitions of each version per query, algorithm and thread count.

```bash
mkdir variant
cp -a 8f9b36d/ParaCOSM variant/
(cd variant && patch -p1 < "$study/packed.patch")
cmake -G 'Unix Makefiles' -S variant/ParaCOSM/CSM -B packed-build \
    -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build packed-build --target csm -j4
ctest --test-dir packed-build -R 'parallel_(turboflux|symbi)' --output-on-failure
bash "$study/build.sh" variant/ParaCOSM/CSM packed-build packed -DINDEXED_SAFE
python3 "$study/matrix.py" "$WORK" 8f9b36d.bin byte --compare packed bits --per-cell 4 --reps 2
python3 -B "$study/compare_packed.py" --dest results --export "$scratch"
```

## Verify the integrated layout switch

The timing comparison used two separate builds. The final CLI exposes both under `PCSM_SAFE_DCS=byte` and `PCSM_SAFE_DCS=bits`. In the final tree the two implementations share their neighbor test. Build the measurement driver against the current matcher to compare both choices with the frozen reference. This check uses 8 spare cores on each of up to four sockets, with per-insertion tracing enabled and the expensive graph scan disabled. Its timings are excluded from all tables. The separate release matrix uses full streams and the original socket pairs for the native sample. Use a fresh result directory for each binary. `packed.csv` reports each thread count separately and `packed-scaling.csv` additionally requires both thread counts to finish. The files with the `release-` prefix use the integrated executable on the smaller 20-file sample.

```bash
bash "$study/build.sh" "$study/../../ParaCOSM/CSM" "$scratch/cli" release -DINDEXED_SAFE
python3 -B "$study/integration.py" "$WORK" release results/real-trace.csv results/integration.csv
sha256sum release > release.sha256
python3 -B "$study/matrix.py" "$WORK" release release-byte --compare release release-bits \
    --layout-pair --per-cell 1 --reps 2
python3 -B "$study/compare_packed.py" --dest results --export "$scratch" --release --release-hash release.sha256
```

## Regenerate the published summaries offline

These steps only need the checked-in tables and Python. Run with assertions enabled. The transient `assessed.csv` is the raw main table with the additional comparison status.

```bash
cd "$study"
python3 -B report.py --native before after
python3 -B chart.py
python3 -B compare_packed.py
python3 -B compare_packed.py --release
python3 -B repeat.py
python3 -B verify.py
```
