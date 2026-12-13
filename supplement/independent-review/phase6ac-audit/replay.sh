#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:---exact}
case "$mode" in
  --exact|--full|--stdlib) ;;
  *) echo 'usage: bash replay.sh [--stdlib|--exact|--full]' >&2; exit 2 ;;
esac
python3 -I -B verify.py
replay() {
    local script=$1 log=$2
    shift 2
    python3 -I -B "$script" "$@" | diff -u "$log" -
    echo "PASS $log"
}
replay pencils/check.py pencils/check.log
if [[ $mode != --stdlib ]]; then
    replay pencils/exact.py pencils/exact.log
    replay examples/exact.py examples/exact.log
    replay examples/upstream.py examples/upstream.log
    replay certificates/replay.py certificates/controls.log controls
fi
if [[ $mode == --full ]]; then
    for key in negctl34 commutant s12 s20 f12 f20 s28 s44; do
        replay certificates/replay.py "certificates/$key.log" "$key"
    done
fi
if [[ -n "${MATHLIB_DIR:-}" ]]; then
    ( cd lean; python3 -I -B check.py )
fi
echo "PASS $mode"
