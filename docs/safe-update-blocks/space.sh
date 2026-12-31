#!/usr/bin/env bash
# Supply a smaller temporary-fill arena to the same planner in a diagnostic copy.
set -euo pipefail
src=$(realpath "$1")
scratch=$(realpath "$2")
here=$(realpath "$(dirname "$0")")
dest="$scratch/space-source"
mkdir "$dest"
cp -R "$src/." "$dest"
python3 - "$dest/core/inter_executor/safe_update/prepare.hpp" <<'PY'
from pathlib import Path
import sys
p = Path(sys.argv[1])
s = p.read_text()
old = "if (quotient->prepareBlocks(rows, delta, n, threads))"
assert s.count(old) == 1
p.write_text("#include <cstdlib>\n" + s.replace(old, """const auto *arg = std::getenv("FILL_MIB");
            const size_t space = arg ? std::strtoul(arg,nullptr,10) << 20 : size_t{2} << 30;
            if (quotient->prepareBlocks(rows, delta, n, threads, space))"""))
PY
cmake -S "$dest" -B "$scratch/space-build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$scratch/space-build" --target csm -j8
bash "$here/../safe-update-index/build.sh" "$dest" "$scratch/space-build" \
    "$scratch/space" -DINDEXED_SAFE -DSAFE_PROFILES
sha256sum "$scratch/space"
