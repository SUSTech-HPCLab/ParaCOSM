#!/usr/bin/env bash
# Build a separate experimental control that leaves inter-term scheduling
# and all kernels intact, but does not partition an individual replay.
set -euo pipefail
src=$(realpath "$1")
work=$(realpath "$2")
here=$(realpath "$(dirname "$0")")
mkdir "$work/control-source"
cp -R "$src/." "$work/control-source"
root="$work/control-source"
python3 - "$root/core/inter_executor/safe_update" <<'PY'
import sys
from pathlib import Path
base = Path(sys.argv[1])
for file, assignment in (
        ("separator.hpp", "parts = std::min(std::max<size_t>(1, n / 8192), (threads + tuples - 1) / tuples);"),
        ("quotient.hpp", "parts = std::clamp<size_t>(std::min(target, n / minimum), 1, bands);")):
    path = base / file
    src = path.read_text()
    assert src.count(assignment) == 1
    path.write_text(src.replace(assignment, "parts = 1;"))
PY
cmake -S "$root" -B "$work/control-build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$work/control-build" --target csm -j8
bash "$here/../safe-update-index/build.sh" "$root" "$work/control-build" \
    "$work/single" -DINDEXED_SAFE -DSAFE_PROFILES
sha256sum "$work/single"
