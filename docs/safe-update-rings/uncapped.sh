#!/usr/bin/env bash
# Diagnostic copy only. Export unsigned 128-bit per-insertion differences
# prior to clamping. Do not use this executable for timings.
set -euo pipefail
src=$(realpath "$1")
work=$(realpath "$2")
here=$(realpath "$(dirname "$0")")
mkdir "$work/audit-source"
cp -R "$src/." "$work/audit-source"
root="$work/audit-source"
python3 - "$root/core/inter_executor/safe_update" <<'PY'
import sys
from pathlib import Path
base = Path(sys.argv[1])
for name in ("quotient", "separator"):
    path = base / (name + ".hpp")
    s = path.read_text()
    def replace(old, new):
        global s
        assert s.count(old) == 1, old
        s = s.replace(old, new)

    if name == "separator":
        replace("std::unique_ptr<size_t[]> partial(new size_t[", "std::unique_ptr<Wide[]> partial(new Wide[")
        replace("size_t *out = partial.get()", "Wide *out = partial.get()")
        replace("out[j] = std::min<Wide>(cap, next - last);", "out[j] = next - last;")
        replace("size_t v = 0;\n            for (size_t i = 0; i < bindings.size();",
                "Wide v = 0;\n            for (size_t i = 0; i < bindings.size();")
        replace("v += std::min(cap - v, partial[i * n + j]);", "v += partial[i * n + j];")
        replace("counts[j] = v;", "counts[j] = std::min<Wide>(cap, v);")
    replace("if (stop)\n            return 0;\n#pragma omp parallel for",
            "if (stop)\n            return 0;\n        std::vector<Wide> raw(n);\n#pragma omp parallel for")
    replace("counts[j] = std::min<Wide>(cap, v);", "raw[j] = v;\n            counts[j] = std::min<Wide>(cap, v);")
    replace("        }\n        return n;\n    }", """        }
        FILE *f = std::fopen(std::getenv("RAW_COUNTS"), "wb");
        if (!f || std::fwrite(raw.data(), sizeof(Wide), n, f) != n || std::fclose(f))
            std::abort();
        return n;
    }""")
    path.write_text("#include <cstdio>\n#include <cstdlib>\n" + s)
PY
cmake -S "$root" -B "$work/audit-build" -DCMAKE_BUILD_TYPE=Release \
    -DPCSM_ENABLE_CUDA=OFF -DCMAKE_CXX_COMPILER=g++-12
cmake --build "$work/audit-build" --target csm -j8
bash "$here/../safe-update-index/build.sh" "$root" "$work/audit-build" \
    "$work/uncapped" -DINDEXED_SAFE -DSAFE_PROFILES
sha256sum "$work/uncapped"
