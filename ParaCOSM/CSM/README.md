# ParaCOSM matcher

Run the following commands from `ParaCOSM/CSM` on Linux. Install CMake 3.16 or
newer, a C++20 compiler with OpenMP, and oneTBB development headers and libraries.
The repository includes Taskflow. Python 3 runs the integration tests.

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPCSM_ENABLE_CUDA=OFF
cmake --build build --target csm -j 8
./build/bin/csm --help
```

The default build includes [CUDA modes](../../README.md#cuda-builds). The
example above builds the CPU modes on machines without CUDA. For a fresh
Makefile build on those machines, use `make -j8 CMAKE_ARGS=-DPCSM_ENABLE_CUDA=OFF`.

To select a compiler, set `CXX=g++-12` or `CXX=icpx` on the first configure
command. Source the oneAPI environment before using `icpx`. Use a separate
build directory when changing compilers. The Makefile runs the same CMake
targets. Running `make -j8` also creates the legacy `build/csm` symlink in a
fresh build directory.

## Run a triangle insertion

The example closes one triangle. Distinct vertex labels give one injective
mapping. The update stream uses the same edge format as the initial graph.

```sh
work=$(mktemp -d)
printf 'v 0 0\nv 1 1\nv 2 2\ne 0 1 0\ne 1 2 0\n' > "$work/data"
printf 'e 0 2 0\n' > "$work/updates"
cat "$work/data" "$work/updates" > "$work/query"
./build/bin/csm -q "$work/query" -d "$work/data" -u "$work/updates" \
  -a parallel_graphflow -m safe_parallel -t 16 --auto-tuning 0 --report-initial 0
```

Expect `1 positive matches.` and `1 edge updates.` See [input formats](../../data/README.md)
and [Safe Update modes](core/inter_executor/README.md). The example also works with
`parallel_turboflux`, `parallel_symbi`, `parallel_newsp` and `parallel_calig`.
In `safe_parallel` the TurboFlux and SymBi
matchers build read-only candidate domains over a known insertion stream.
Choose `batch3` to exercise their original mutable DCS propagation instead.
The default candidate layout is `byte`. Prefix the command with
`PCSM_SAFE_DCS=bits` to use the optional packed candidate filters.
Use `PCSM_SAFE_DCS=auto` for [runtime selection](../../docs/safe-update-balance/README.md)
between packed columns and skipping optional columns. This also enables adaptive
scheduling and replay summaries in the shared search code.
With `PCSM_SAFE_DCS=cost`, the [runtime model](../../docs/safe-update-cost/MODEL.md)
estimates candidate visits for both column construction and subtree splitting.
It also enables bounded local joins and incremental counts on eligible typed patterns.
See the [comparison with auto](../../docs/safe-update-cost/README.md) for coverage,
scaling and counting limits. Keep `--report-initial 0` when measuring incremental matching alone.

Directory runs use the same matcher factory and isolate queries with fork.
The six CSV columns are directory, query, matches, mode, incremental ms and
threads. Treat `UNSUPPORTED`, `TIMEOUT` and `CRASH` as missing counts.
The directory watchdog includes child setup. A single-query incremental
timeout exits with status 124. Unsupported combinations exit with status 2.
The NewSP and CaLiG adapters support CPU insertions with `-m safe_parallel`.
Both default to `PCSM_SAFE_DCS=cost`. Here `byte` forces a full neighborhood
scan, `bits` uses run lengths and frequency masks when available, and `cost`
can skip optional filters entirely. The standalone NewSP executable and the
mutable CaLiG index are separate implementations. If initial counts are
requested with either adapter in this mode, GraphFlow counts the base graph
before the incremental timer. See the [four-engine study](../../docs/safe-update-rings/README.md).

## Test

```sh
cmake --build build --target check-safe-update -j 8
# Or run specific checks after building the targets.
(cd build && ctest -R 'safe_update[.](adaptive|invariants|partitions)$' --output-on-failure)
```

`make check` also runs the full suite. The [test registry](tests/SafeUpdateTests.cmake)
wires the [C++ invariants](tests/safe_update_invariants.cpp) and the existing
[Python checks](scripts/) into CTest. Tests generate their inputs locally and
need no downloaded datasets. Linux adds the leaf-index and NUMA placement
checks. CTest skips the placement check when two suitable nodes are unavailable.
Use `-DBUILD_TESTING=OFF` to configure a build without tests.

For historical benchmarks, use the [experiment index](../../docs/README.md).

## Acknowledgement

This project codes is adapted from [ContinuousSubgraphMatching](https://github.com/RapidsAtHKUST/ContinuousSubgraphMatching), 
which is licensed under the MIT License.  
We would like to thank the original authors for their great work.

