#!/usr/bin/env bash
# Run from a clone with both commits and the Amazon AZ dataset. The CPU
# numbers in bench assume the eight-node Xeon 8160 benchmark machine.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
data=$(cd "${AZ:?set AZ to the Amazon data directory}" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/safe-loc.XXXXXX")
echo "Results directory: $work"
cd "$work"
ln -s "$data" az
mkdir previous
cp "$here"/../safe-update-numa/{distinct100,complete8v}.csv previous/
cp "$here"/{bench,catalog.csv,paired.py,sweep.py,all_traces.py,verify_traces.py,control.py,prepare-controls,compile} .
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
build_code fef6c108903d2773720590e1f01c221f90392b38 old
build_code c3c6f9e0c59d6d97143fb339162386e82f7ed1b7 new
(
    cd new-src
    cp ParaCOSM/CSM/core/inter_executor/safe_updates.cpp .
    python3 "$here"/packcheck.py
    cp ../{compile,prepare-controls} .
    cp ../old-src/ParaCOSM/CSM/core/inter_executor/safe_updates.cpp base.cpp
    cp "$here"/{make_controls.py,make_layouts.py,pmu.py,pmu_summary.py,measure-pmu,test-gate,diag.py,diag.hpp,diags,samples.py} .
    ln -s ../az az
    ln -s ../bench bench
    ln -s ../previous previous
    ln -s ../old old
    ln -s ../new new
    ./prepare-controls
    cp viewonly twokey rescan controls.sha256 ..
)
sha256sum -c controls.sha256
python3 new-src/ParaCOSM/CSM/scripts/check_recursive.py ./new --numa
python3 new-src/ParaCOSM/CSM/scripts/check_locality.py ./new
PYTHONPATH=$PWD/new-src/ParaCOSM/CSM/scripts python3 "$here"/check_bound.py ./new
python3 sweep.py | tee sweep.log
python3 all_traces.py | tee traces.log
python3 verify_traces.py
python3 control.py | tee control.log
python3 paired.py | tee paired.log
echo "Results directory: $work"
