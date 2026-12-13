#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
mode=${1:---quick}
case "$mode" in
  --quick|--full) ;;
  *) echo 'usage: bash replay.sh [--quick|--full]' >&2; exit 2 ;;
esac
python3 -I -B verify.py
replay() {
    local script=$1 log=$2
    shift 2
    python3 -I -B "$script" "$@" | diff -u "$log" -
    echo "PASS $log"
}
replay obstructions/classify.py obstructions/classify.log
replay certificates/lines.py certificates/lines.log
replay certificates/scalar.py certificates/isolated.log
replay review/logs.py review/logs.log
if [[ $mode == --full ]]; then
    for k in negative block scalar; do
        replay certificates/upstream.py "certificates/$k.log" "$k"
    done
fi
echo "PASS $mode"
