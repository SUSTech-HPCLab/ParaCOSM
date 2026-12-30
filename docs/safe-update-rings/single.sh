#!/usr/bin/env bash
# Build a separate experimental control that leaves inter-term scheduling
# and all kernels intact, but does not partition an individual replay.
set -euo pipefail
# With a third argument "coarse", keep the full worker team but
# limit the nominal quotient slice budget for a diagnostic comparison.
mode=${3:-single}
[[ "$mode" == single || "$mode" == coarse || "$mode" == tail ]]
prefix=control
if [[ "$mode" != single ]]; then prefix="$mode"; fi
src=$(realpath "$1")
work=$(realpath "$2")
here=$(realpath "$(dirname "$0")")
mkdir "$work/$prefix-source"
cp -R "$src/." "$work/$prefix-source"
root="$work/$prefix-source"
python3 - "$root/core/inter_executor/safe_update" "$mode" <<'PY'
import sys
from pathlib import Path
base = Path(sys.argv[1])
if sys.argv[2] == "tail":
    # Cross the two calibration modes with two replay layouts, leaving
    # the cost policy and the rest of its scheduling decisions in place.
    for file, old, new in (
            ("probe.hpp", "const SearchCost *model = nullptr;",
             'const SearchCost *model = nullptr;\n    bool calibrate = std::getenv("DIAG_PAIR") != nullptr;'),
            ("probe.hpp", "if (support && !model)", "if (support && (!model || calibrate))"),
            ("replay.hpp", "grain(fine ? 2 :", 'grain(fine && !std::getenv("DIAG_DEFAULT") ? 2 :')):
        path = base / file
        src = path.read_text()
        assert src.count(old) == 1
        path.write_text(src.replace(old, new))
    sys.exit()
if sys.argv[2] == "coarse":
    path = base / "quotient.hpp"
    src = path.read_text()
    expr = "size_t target = capacity / tasks;"
    assert src.count(expr) == 1
    path.write_text(src.replace(expr, "size_t target = std::min<size_t>(16, capacity) / tasks;"))
    sys.exit()
for file, assignment in (
        ("separator.hpp", "parts = std::min(std::max<size_t>(1, n / 8192), (threads + tuples - 1) / tuples);"),
        ("quotient.hpp", "parts = std::clamp<size_t>(std::min(target, n / minimum), 1, bands);")):
    path = base / file
    src = path.read_text()
    assert src.count(assignment) == 1
    path.write_text(src.replace(assignment, "parts = 1;"))
PY
cmake -S "$root" -B "$work/$prefix-build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$work/$prefix-build" --target csm -j8
bash "$here/../safe-update-index/build.sh" "$root" "$work/$prefix-build" \
    "$work/$mode" -DINDEXED_SAFE -DSAFE_PROFILES
sha256sum "$work/$mode"
