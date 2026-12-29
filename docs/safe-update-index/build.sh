#!/bin/bash
set -euo pipefail
# Use a dedicated CPU-only CMake build, then replace the CLI entry point.
root=$(realpath "$1")
build=$(realpath "$2")
out=$(realpath "$3")
src=$(realpath "$(dirname "$0")/bench.cpp")
shift 3
cd "$build"
g++-12 -O3 -DNDEBUG -DPCSM_CPU_ONLY -std=gnu++20 -fopenmp -I"$root" -I"$root/external" "$@" -c "$src" -o "$out.o"
read -ra args < CMakeFiles/csm.dir/link.txt
for i in "${!args[@]}"; do
    case "${args[i]}" in
        */main.cpp.o) args[i]="$out.o";;
        bin/csm) args[i]="$out";;
    esac
done
"${args[@]}"
