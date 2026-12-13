#!/bin/bash
set -euo pipefail
umask 077
cd "$(dirname "$0")"
t=$(mktemp -d)
trap 'rm -rf "$t"' EXIT
mkdir "$t/results" "$t/second"
CXX="${CXX:-c++}"
opts=(-std=c++17 -march=native -Wall -Wextra -Werror)
"$CXX" "${opts[@]}" -O3 independent.cpp -o "$t/first"
"$CXX" "${opts[@]}" -O3 -DSECOND_FIELD -fsanitize=undefined -fno-sanitize-recover=all independent.cpp -o "$t/secondcheck"
run_field(){
  local mode=$1 exe=$2
  for i in 0 1 2 3 4;do
    nice -n 10 "$exe" ../inputs/scripts/A28/h12.txt ../inputs/scripts/A28/sig.txt "$i" 495 "$t/$mode/$i.txt" >"$t/$mode/$i.log"
    diff -u "$mode/$i.log" "$t/$mode/$i.log"
    echo "PASS $mode, involution $i"
  done
}
run_field results "$t/first" &
a=$!
run_field second "$t/secondcheck" &
b=$!
wait "$a"
wait "$b"
python3 -I -B summary.py "$t/results" "$t/second" | diff -u summary.log -
echo "PASS both full order-12 enumerations and complete identity exception lists"
