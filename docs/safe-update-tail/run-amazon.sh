#!/bin/bash
# Requires the CPU numbering in cpu.txt, GNU OpenMP and the Ubuntu tools used by bench.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "${SOURCE_REPO:-$here}" rev-parse --show-toplevel)
data=$(cd "${AZ:?set AZ to the Amazon data directory}" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/pcsm-tail.XXXXXX")
echo "Experiment directory $work"
cd "$work"
ln -s "$data" az
mkdir previous
cp -R "$here/milestone" .
if test -d "$here/previous";then
    cp "$here"/previous/*.csv previous/
else
    cp "$here"/../safe-update-locality/{distinct100,complete8v,trials}.csv previous/
    cp "$here"/{previous_slow8,complete_unique100}.csv previous/
fi
cp "$here"/{bench,routing.py,pairs.py,repeat_tail.py,catalog.csv,control.py,sweep.py,all_traces.py,verify_traces.py,compile,make_control.py,probe.py,take.py,pilot,*.sha256} .
cp "$here"/{compare_weights.py,stats.py,validate.py,summarize.py,results.py,rounds.py,degrees.csv,report.py,template.html,dashboard.py,topology.json} .
chmod +x bench compile pilot
cp bench fixed-bench
unset PCSM_SAFE_VERIFY PCSM_SAFE_TRACE OMP_THREAD_LIMIT PCSM_TEST_GAP OMP_PLACES
for f in inputs additional reserve;do sha256sum -c "$f.sha256" >"$f.ok";done
build_code() {
    local rev=$1 name=$2
    mkdir "$name-src"
    git -C "$repo" archive "$rev" ParaCOSM/CSM | tar xf - -C "$name-src"
    cmake -S "$name-src/ParaCOSM/CSM" -B "$name-src/build" -DCMAKE_CXX_COMPILER=g++-12 -DCMAKE_BUILD_TYPE=Release
    cmake --build "$name-src/build" -j12 --target csm
    cp "$name-src/build/bin/csm" "$name"
}
build_code 44e5dff9e382ba1ab17988a70c1b3e00f3ae6c5a old
build_code 5e38330ed1fc67b58639e8fe598f49c0558ae892 new
(cd old-src;sha256sum -c ../previous.sha256)
(cd new-src;sha256sum -c ../new.sha256)
(
 cd new-src
 cp ParaCOSM/CSM/core/inter_executor/safe_updates.cpp .
 cp ../old-src/ParaCOSM/CSM/core/inter_executor/safe_updates.cpp base.cpp
 cp ../{make_control.py,take.py,probe.py,routing.py,control.py} .
 python3 routing.py build
 python3 make_control.py
 python3 take.py
 python3 probe.py base safe_updates
 sed 's/flags -g0/flags/' ../compile >cc
 bash cc nocopy oldtail diag_base diag_safe_updates readcheck routing
 cp nocopy oldtail diag_base diag_safe_updates readcheck routing ..
)
sha256sum routing >routing.sha256
sha256sum old new >binaries.sha256
sha256sum new old nocopy oldtail >controls.sha256
python3 new-src/ParaCOSM/CSM/scripts/check_leaf_index.py ./new >index.log
python3 new-src/ParaCOSM/CSM/scripts/check_recursive.py ./new --numa
./pilot samples diag_base
python3 sweep.py | tee sweep.log
python3 all_traces.py | tee traces.log
python3 verify_traces.py
./pilot after diag_safe_updates
python3 control.py | tee control.log
python3 routing.py measure | tee routing.log
python3 pairs.py measure | tee paired.log
python3 repeat_tail.py measure | tee repeat.log
python3 results.py --final >summary.log
python3 validate.py
python3 rounds.py
python3 summarize.py
python3 routing.py reduce
python3 pairs.py reduce
python3 repeat_tail.py reduce
python3 dashboard.py
python3 report.py
echo "Experiment directory $work"
