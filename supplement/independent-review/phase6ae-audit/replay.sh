#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:---exact}
case "$mode" in
  --exact|--full|--records) ;;
  *) echo 'usage: bash replay.sh [--records|--exact|--full]' >&2; exit 2 ;;
esac
python3 -I -B verify.py
replay() {
    local script=$1 log=$2
    shift 2
    python3 -I -B "$script" "$@" | diff -u "$log" -
    echo "PASS $log"
}
replay certificates/controls.py certificates/controls.log
replay witnesses/check.py witnesses/check.log
if [[ $mode != --records ]]; then
    replay certificates/exact.py certificates/independent.log
fi
if [[ $mode == --full ]]; then
    for key in witness_all scalarC replayC3 escape negC exact22_s3; do
        replay certificates/replay.py "certificates/$key.log" "$key"
    done
    replay certificates/escape_capture.py certificates/escape_capture.log
fi
echo "PASS $mode"
