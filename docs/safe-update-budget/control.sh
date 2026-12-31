#!/usr/bin/env bash
# Recompile only Safe Update. Use the same CMake objects and benchmark entry point.
set -euo pipefail
src=$(realpath "$1")
build=$(realpath "$2")
main=$(realpath "$3")
out=$(realpath "$4")
setup="$out-source"
mkdir "$setup"
cp -r "$src"/core/inter_executor/safe_update* "$setup/"
case "$(basename "$out")" in
    automatic) ;;
    manual)
        grep -Fq 'if (!tree.core && parts > 1)' "$setup/safe_update/quotient.hpp"
        sed -i 's/if (!tree.core \&\& parts > 1)/if (false)/' "$setup/safe_update/quotient.hpp" ;;
    alternating)
        grep -Fq 'if (support || model)' "$setup/safe_update/probe.hpp"
        sed -i 's/if (support || model)/if (support \&\& !model)/' "$setup/safe_update/probe.hpp" ;;
    *) exit 2 ;;
esac
g++-12 -std=gnu++20 -O3 -fopenmp -DNDEBUG -DPCSM_CPU_ONLY -I"$src" -I"$src/external" \
    -c "$setup/safe_updates.cpp" -o "$out.o"
cd "$build"
read -ra args < CMakeFiles/csm.dir/link.txt
for i in "${!args[@]}"; do
    case "${args[i]}" in
        */main.cpp.o) args[i]="$main" ;;
        */safe_updates.cpp.o) args[i]="$out.o" ;;
        bin/csm) args[i]="$out" ;;
    esac
done
"${args[@]}"
sha256sum "$out"
