#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:---exact}
case "$mode" in
  --exact|--full|--frame) ;;
  *) echo 'usage: bash replay.sh [--frame|--exact|--full]' >&2; exit 2 ;;
esac
python3 -I -B verify.py
replay() {
    local script=$1 log=$2
    shift 2
    python3 -I -B "$script" "$@" | diff -u "$log" -
    echo "PASS $log"
}
replay frame/recover.py frame/recover.log
replay frame/obstruction.py frame/obstruction.log
if [[ $mode != --frame ]]; then
    replay certificates/seed.py certificates/seed.log
    replay certificates/replay.py certificates/controls.log controls
    replay certificates/replay.py certificates/scalarB.log scalarB
    replay frame/geometry.py frame/geometry.log
    replay frame/negative.py frame/negative.log
fi
if [[ $mode == --full ]]; then
    replay certificates/stock.py certificates/stock1.log 1
    replay certificates/stock.py certificates/stock51.log 51
    replay certificates/replay.py certificates/hunt2B.log hunt2B
    replay certificates/replay.py certificates/negB.log negB
fi
echo "PASS $mode"
