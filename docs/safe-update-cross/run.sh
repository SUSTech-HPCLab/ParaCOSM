#!/bin/bash
# Run from the repository with a new WORK directory on scratch storage.
set -euo pipefail
ulimit -c 0
here=$(cd "$(dirname "$0")" && pwd)
repo=$(git -C "$here" rev-parse --show-toplevel)
work=${WORK:?point WORK at a dedicated scratch directory}
stage=${1:-setup}
if [[ $stage == setup ]];then
    data=$(cd "${DATASETS_ROOT:?set DATASETS_ROOT to the parent of amazon,livejournal,lsbench,orkut}" && pwd)
    mkdir -p "$work"
    if [[ -n "$(ls -A "$work")" ]];then echo 'Use a fresh WORK directory for setup.';exit 1;fi
    cd "$work"
    mkdir exp
    ln -s "$data" data
    cp "$here"/{dashboard.html.in,*.cpp,*.py,*.sha256,cc,cc-fast,build-tools,linkfast,pack-all,heldout,suite,sanitize,verify-pair,cli-check,cli-more,check-early,oracle-check,check-window,legacy-fix,followup,workbalance} .
    cp -r "$here"/{controls,followup-src,layout,planner} .
    chmod +x cc cc-fast build-tools linkfast pack-all heldout suite sanitize verify-pair cli-check cli-more check-early oracle-check check-window legacy-fix followup workbalance controls/replay followup-src/run layout/run layout/sanitize-buffer planner/run
else
    cd "$work"
fi
export TMPDIR=$PWD/exp TMP=$PWD/exp TEMP=$PWD/exp
unset PCSM_SAFE_VERIFY PCSM_SAFE_TRACE OMP_THREAD_LIMIT OMP_PLACES GOMP_CPU_AFFINITY OMP_WAIT_POLICY GOMP_SPINCOUNT
case $stage in
setup)
    git -C "$repo" archive 0bbce27b86b210a0e85a0250d3d99b056f50ea12 ParaCOSM/CSM | tar xf -
    src=ParaCOSM/CSM/core/inter_executor/safe_updates.cpp
    cp "$src" base.cpp
    git -C "$repo" show bd38f9820c636f1c662b4b58260331e94b2f5604:"$src" >candidate.cpp
    git -C "$repo" show bd38f9820c636f1c662b4b58260331e94b2f5604:ParaCOSM/CSM/scripts/check_projection.py >check_projection.py
    fixed=847a5d2b21b9636ab7003a5f2a2396ebbb14ae51
    git -C "$repo" show "$fixed":ParaCOSM/CSM/core/inter_executor/inter_executor.cpp >ix.cpp
    git -C "$repo" show "$fixed":ParaCOSM/CSM/matching_executor/Parallel_GraphFlow/parallel_graphflow.cpp >gf.cpp
    git -C "$repo" show "$fixed":ParaCOSM/CSM/scripts/check_batch_labels.py >check_batch_labels.py
    cp candidate.cpp candidate-cli.cpp
    python3 legacy.py
    sha256sum -c inputs.sha256
    python3 catalog.py >catalog.csv
    python3 classes.py >classes.csv
    cmp catalog.csv "$here/catalog.csv"
    cmp classes.csv "$here/classes.csv"
    cmake -S ParaCOSM/CSM -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_CXX_COMPILER=g++-12 -G 'Unix Makefiles' >config.log
    cmake --build build -j12 --target csm >compile.log 2>&1
    cp build/bin/csm base
    ./build-tools pack runner runfast legacy
    cp runner ref
    ./cc-fast candidate
    ./linkfast ref candidate
    ./cc candidate-cli
    ./pack-all
    sha256sum -c cache.sha256
    g++-12 -O3 audit.cpp -o audit
    ./audit AZ LJ LS OK >audit.csv
    cmp audit.csv "$here/audit.csv"
    g++-12 -std=c++20 -O3 labels.cpp -o labels
    ./labels AZ LJ LS OK >labels.csv
    cmp labels.csv "$here/labels.csv"
    python3 eligibility.py >eligibility.csv
    cmp eligibility.csv "$here/eligibility.csv"
    ;;
controls) ./controls/replay ;;
checks)
    ./suite candidate-cli | tee exp/suite.log
    if grep -q FAIL exp/suite.log;then exit 1;fi
    ./cli-check base ref
    ./cli-more base ref
    PCSM_SAFE_VERIFY=1 ./verify-pair candidatef
    CAP=10 python3 verifytraces.py reff candidatef 0 4 4096 0 >exp/cand-traces.log
    python3 collect-checks.py
    ./legacy-fix
    python3 check_batch_labels.py ./fix-cli
    ./oracle-check | tee exp/oracle.log
    ./check-window | tee exp/window.log
    ./sanitize
    ;;
pilot)
    python3 screen.py first reff,candidatef AZ,LJ,LS,OK 0:10 16,32 6 0 1 >exp/first.log
    python3 validate.py first 0 10 1
    ;;
modes)
    for lim in 4096 0;do
        python3 screen.py "modes$lim" legacy/batch3,legacy/safe_omp,legacy/safe_tf,candidatef AZ,LJ,LS,OK 0:1 16,32 6 "$lim" 1 >"exp/modes$lim.log"
    done
    python3 export.py modes4096 modes0 >modes.csv
    python3 mode_report.py
    ;;
held)
    ./heldout | tee exp/held.time
    python3 export.py first held >trials.csv
    ;;
repeat|long|scale) ./followup "$stage" ;;
secondary)
    ./followup-src/run build
    ./followup-src/run diagnose
    ;;
later) ./followup-src/run evaluate ;;
layout)
    ./layout/run build
    ./layout/run diagnose
    ./layout/run check
    ;;
confirm) ./layout/run confirm ;;
planner)
    ./planner/run build
    ./planner/run pilot
    ;;
extra) ./planner/run extra ;;
balance)
    ./workbalance
    python3 balance_report.py
    python3 worker_figure.py
    ;;
adverse)
    python3 adverse.py >exp/adverse.log
    python3 export.py adverse >adverse.csv
    ;;
steps)
    if [[ ! -f sparse.cpp ]];then ./controls/replay sources;fi
    sha256sum -c sources.sha256
    ./cc-fast typed sparse skew mix
    ./linkfast typed sparse skew mix
    python3 adverse.py lssteps >exp/lssteps.log
    python3 export.py lssteps >lssteps.csv
    ;;
flags)
    for name in lsflags azflags lslong;do
        python3 adverse.py "$name" >"exp/$name.log"
        python3 export.py "$name" >"$name.csv"
    done
    ;;
analyze)
    python3 crosscheck.py | tee crosscheck.txt
    python3 summarize.py
    python3 dashboard.py
    python3 uncertainty.py
    python3 extensions.py
    if [[ -f synced.csv ]];then python3 balance_report.py;python3 worker_figure.py;fi
    if [[ -f scale.csv ]];then python3 scaling.py;fi
    python3 tables.py
    python3 regressions.py
    if [[ -f tune.csv ]];then python3 tuning_report.py;fi
    ;;
*) echo "Unknown stage $stage";exit 2 ;;
esac
