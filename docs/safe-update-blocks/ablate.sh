#!/usr/bin/env bash
# Rebuild a diagnostic copy with both kinds of read-only reuse disabled.
set -euo pipefail
src=$(realpath "$1")
scratch=$(realpath "$2")
here=$(realpath "$(dirname "$0")")
dest="$scratch/unshared-source"
mkdir "$dest"
cp -R "$src/." "$dest"
python3 - "$dest/core/inter_executor/safe_update" <<'PY'
from pathlib import Path
import sys
for file, old, new in [
    ("block_plan", "const auto key = probe.signature();", "const std::vector<uint> key;"),
    ("triple_plan", "index->reuse |= 1u << i;", "index->reuse = 0;"),
]:
    p = Path(sys.argv[1]) / (file + ".inl")
    text = p.read_text()
    assert text.count(old) == 1
    p.write_text(text.replace(old, new))
PY
cmake -S "$dest" -B "$scratch/unshared-build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$scratch/unshared-build" --target csm -j8
bash "$here/../safe-update-index/build.sh" "$dest" "$scratch/unshared-build" \
    "$scratch/unshared" -DINDEXED_SAFE -DSAFE_PROFILES
sha256sum "$scratch/unshared"
