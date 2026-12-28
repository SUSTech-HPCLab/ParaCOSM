#!/bin/bash
# Reproduce on the Linux CPU layout in cpu.txt. Work in a fresh directory.
set -euo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "${SOURCE_REPO:-$here}" rev-parse --show-toplevel)
az=$(cd "${AZ:?set AZ to the Amazon directory with data_graph and 6v,7v,8v queries}" && pwd)
work=$(mktemp -d "${TMPDIR:-/tmp}/pcsm-sharing.XXXXXX")
echo "Logs and results will be in $work"
cd "$work"
ln -s "$az" az
mkdir previous
prev="$here/../safe-update-fusion"
if [[ -d "$here/previous" ]];then prev="$here/previous";fi
cp "$prev"/{distinct100,complete8v,trials,trace_hashes}.csv previous/
if [[ -f "$prev/previous_slow8.csv" ]];then lists="$prev";else lists="$here/../safe-update-tail";fi
cp "$lists"/{previous_slow8,complete_unique100}.csv previous/
cp "$here"/{bench,cc,refresh.py,baseline.py,catalog.csv,degrees.csv,controls.py,compare.py,sweep.py,all_traces.py,verify_traces.py,*.sha256} .
cp "$here"/{prior_layout.csv,prior_trials.csv,retirement.py,report.py,analyze,stats.py,results.py,rounds.py,summarize.py,validate.py,template.html,dashboard.py,topology.json} .
cp bench fixed-bench
chmod +x cc bench fixed-bench analyze
unset PCSM_SAFE_VERIFY PCSM_SAFE_TRACE OMP_THREAD_LIMIT PCSM_TEST_GAP OMP_PLACES
for f in inputs additional reserve;do sha256sum -c "$f.sha256" >"$f.ok";done
git -C "$repo" archive 94c2fcaca09e9eb82c3e0d7772fda48403149bf2 ParaCOSM/CSM | tar xf -
sha256sum -c previous.sha256 >previous.ok
cp ParaCOSM/CSM/core/inter_executor/safe_updates.cpp base.cpp
cmake -S ParaCOSM/CSM -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++-12 -G 'Unix Makefiles' >config.log
cmake --build build -j12 --target csm >compile-old.log 2>&1
cp build/bin/csm old
date >baseline.start
python3 refresh.py >baseline.log
date >baseline.end
git -C "$repo" archive fd42a6ab5724586bd14aaf1a488ed4841cec9676 ParaCOSM/CSM | tar xf -
sha256sum -c new.sha256 >new.ok
cp ParaCOSM/CSM/core/inter_executor/safe_updates.cpp safe_updates.cpp
# Archive timestamps need not be newer than the existing objects.
touch ParaCOSM/CSM/core/inter_executor/safe_updates.cpp
cmake --build build -j12 --target csm >compile.log 2>&1
cp build/bin/csm new
python3 controls.py
./cc fixed separate diag_old diag_new
sha256sum old new fixed separate diag_old diag_new >controls.sha256
for t in leaf_index leaf_runs replay split recursive factors multicycle locality; do
    python3 "ParaCOSM/CSM/scripts/check_$t.py" ./new >"$t.log"
done
python3 ParaCOSM/CSM/scripts/check_recursive.py ./new --numa >numa.log
date >sweep.start
python3 sweep.py >sweep.log
date >sweep.end
python3 all_traces.py >traces.log
python3 verify_traces.py
date >control.start
sha256sum -c controls.sha256
python3 compare.py >control.log
date >control.end
./analyze
echo "Results in $work"
