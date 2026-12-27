#!/usr/bin/env bash
# Run from a clone with both commits and the Amazon AZ dataset. The CPU
# numbers in bench assume the eight-node Xeon 8160 benchmark machine.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
data=$(cd "${AZ:?set AZ to the Amazon data directory}" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/safe-numa.XXXXXX")
echo "Results directory: $work"
cd "$work"
ln -s "$data" az
mkdir previous
cp "$here"/../safe-update-recursive/{distinct100,complete8v}.csv previous/
cp "$here"/{bench,catalog.csv,sweep.py,all_traces.py,verify_traces.py,control.py,prepare-controls,compile} .
cp bench fixed-bench
chmod +x fixed-bench bench prepare-controls
unset PCSM_SAFE_VERIFY PCSM_SAFE_TRACE OMP_THREAD_LIMIT PCSM_TEST_GAP
for manifest in inputs additional reserve
do
    sha256sum -c "$here/$manifest.sha256" >"$manifest.ok"
done
build_code() {
    local rev=$1 name=$2
    mkdir "$name-src"
    git -C "$repo" archive "$rev" ParaCOSM/CSM | tar xf - -C "$name-src"
    cmake -S "$name-src/ParaCOSM/CSM" -B "$name-src/build" -DCMAKE_CXX_COMPILER=g++-12 -DCMAKE_BUILD_TYPE=Release
    cmake --build "$name-src/build" -j12 --target csm
    cp "$name-src/build/bin/csm" "$name"
}
build_code 1250c4dedb4dd2d9074161bda3046baeca6957f1 old
build_code 5a4ab5e59a68f307155e5b1e387bb36dc0066337 new
(
    cd new-src
    cp ParaCOSM/CSM/core/inter_executor/safe_updates.cpp .
    cp ../{compile,prepare-controls} .
    ln -s ../old old
    ln -s ../new new
    ./prepare-controls
    cp flat nopair controls.sha256 ..
)
sha256sum -c controls.sha256
python3 new-src/ParaCOSM/CSM/scripts/check_recursive.py ./new --numa
python3 sweep.py | tee sweep.log
python3 all_traces.py | tee traces.log
python3 verify_traces.py
python3 control.py | tee control.log
echo "Results directory: $work"
