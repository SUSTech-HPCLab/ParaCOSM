#!/bin/bash
set -euo pipefail
ulimit -c 0
here=$(cd "$(dirname "$0")" && pwd)
cross=$here/../safe-update-cross
repo=$(git -C "$here" rev-parse --show-toplevel)
work=${WORK:?set WORK to a dedicated scratch directory}
stage=${1:-setup}
if [[ "$stage" == setup ]];then
    bash "$cross/run.sh" setup
    cd "$work"
    ./legacy-fix
    sha=$(cat "$here/engine.txt")
    git -C "$repo" show "$sha:ParaCOSM/CSM/core/inter_executor/safe_updates.cpp" >switch.cpp
    git -C "$repo" show "$sha:ParaCOSM/CSM/scripts/check_adaptive.py" >check_adaptive.py
    cp "$here"/{ablate,adapt_stats,adapt_export,control,matrix,trace_table,graph_checks,check_retries}.py .
    cp "$here"/{tests-adaptive,stress-tests,controls-adaptive,link-eval,engine.txt} .
    cp "$here/pilot/azfirst.csv" .
    cp "$here"/{follow,dispatch.py,sensitivity.py,rescue.py,rebalance.py,recalibrate,recheck_trace.py} .
    chmod +x follow recalibrate
    cp "$cross/regressions.csv" .
    chmod +x tests-adaptive stress-tests controls-adaptive link-eval
    python3 ablate.py
    ./cc-fast switch stress prior other nofilter
    ./link-eval gold switch stress prior other nofilter
    sha256sum goldf switchf priorf otherf nofilterf stressf gold-cli switch-cli stress-cli switch.cpp candidate.cpp gf.cpp ix.cpp check_adaptive.py >adaptive.sha256
    exit 0
fi
cd "$work"
export TMPDIR=$PWD/exp TMP=$PWD/exp TEMP=$PWD/exp
unset PCSM_SAFE_VERIFY PCSM_SAFE_TRACE OMP_THREAD_LIMIT OMP_PLACES GOMP_CPU_AFFINITY OMP_WAIT_POLICY GOMP_SPINCOUNT
sha256sum -c adaptive.sha256
case "$stage" in
    suite|sanitizers) ./tests-adaptive "$stage" ;;
    main|rep|long) python3 matrix.py "$stage" ;;
    az|ls|prior) ./controls-adaptive "$stage" ;;
    adverse) cp report/regressions.csv adaptive_flags.csv; ./controls-adaptive adverse ;;
    variants) ./recalibrate build ;;
    extras)
        ./follow build
        ./follow test | tee follow-tests.txt
        ./follow outlier
        ./follow rescue
        ./follow margin
        ./follow dispatch
        ./recalibrate build
        sha256sum -c "$here/adaptive-sources.sha256"
        ./recalibrate flags
        ./recalibrate broad
        ./recalibrate narrow
        python3 recheck_trace.py >exp/recheck_trace.log
        cpus=$(for n in 0 1 2 3;do seq $((n*48+32)) 2 $((n*48+46));done|paste -sd,)
        for b in interleave relax wider;do
            echo "$b"
            taskset -c "$cpus" python3 check_adaptive.py "./$b-cli" 24
        done | tee calibration-tests.txt
        python3 screen.py rtconfirm32 widerf,interleavef,switchf AZ 0:100 32 6 0 1 >exp/rtconfirm32.log
        python3 adapt_export.py rtconfirm32 >rtconfirm32.csv
        python3 screen.py rttransfer switchf,interleavef AZ,LJ,LS,OK 10:14 16,32 6 0 1 >exp/rttransfer.log
        python3 adapt_export.py rttransfer >rttransfer.csv
        ;;
    report) python3 "$here/report.py" --data . --out report ;;
    *) echo "Unknown stage $stage" >&2; exit 2 ;;
esac
