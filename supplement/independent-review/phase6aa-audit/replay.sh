#!/bin/bash
# Complete offline replay. No network operations or higher-order construction jobs.
set -euo pipefail
umask 077
cd "$(dirname "$0")"
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
mode="${1:---stored}"
case "$mode" in --stored|--full) ;; *) echo "usage: bash replay.sh [--stored | --full]" >&2;exit 2;; esac
python3 -I -B verify.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
runlog(){
  local driver="$1"; shift
  python3 -I -B "$driver.py" "$@" | diff -u "$driver.log" -
  echo "PASS $driver"
}
runlog group/check
python3 -I -B group/derive.py
runlog census/summary
runlog census/crosscheck
runlog controls/identity
python3 -I -B -c "import lzma,sys;sys.stdout.buffer.write(lzma.open('census/exceptions.txt.xz','rb').read())" >"$tmp/identity.txt"
runlog controls/obstruction "$tmp/identity.txt"
runlog controls/speed
runlog certificates/check
runlog certificates/source
runlog certificates/prefix
runlog certificates/targeted
if [[ "$mode" == --full ]];then bash census/replay.sh;fi
echo "PASS $mode"
