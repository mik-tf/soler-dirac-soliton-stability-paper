#!/bin/sh
# Rebuild and rerun the interval certificate at -O2 and -O0 and compare.
# Usage: sh replay.sh <build directory> [processes, default 2]
# About 12 minutes in all with 8 processes on an 8-core machine.
set -eu
D="${1:?build directory}"; NP="${2:-2}"; cd "$(dirname "$0")"
F="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"
for O in 2 0; do
  gcc $F -O$O -o "$D/soler_O$O" soler_cert.c
  objdump -d --no-show-raw-insn "$D/soler_O$O" > "$D/dis_O$O"
  c() { grep -cE "$1" "$D/dis_O$O" || true; }
  echo "soler O$O: fma $(c 'vfn?m(add|sub)') hwsqrt $(c 'v?sqrt[sp][sd]') x87 $(c ':[[:space:]]+f(ld|st|add|mul|sub|div|ild|ist|sqrt|xch)([[:space:]]|$)') libm $(ldd "$D/soler_O$O" | grep -c libm || true)"
done
export D
# One queue for both levels, slow -O0 jobs first, so that no process waits between the passes.
for O in 0 2; do
  i=0
  while [ $i -le 33 ]; do echo "$O ev$(printf %02d $i) evans $i"; i=$((i+1)); done
  for f in points sign0 profile; do echo "$O $f $f"; done
done > "$D/queue"
xargs -P "$NP" -L 1 sh -c 'O=$1; n=$2; shift 2; "$D/soler_O$O" "$@" > "$D/${n}_O$O.txt" 2>&1 || { echo "FAIL -O$O $*"; tail -n 1 "$D/${n}_O$O.txt"; exit 255; }' sh < "$D/queue"
for O in 2 0; do cat "$D"/ev??_O$O.txt > "$D/evans_O$O.txt"; done
for f in profile evans sign0 points; do
  a=$(sha256sum < "$D/${f}_O2.txt" | cut -c1-64); b=$(sha256sum < "$D/${f}_O0.txt" | cut -c1-64)
  [ "$a" = "$b" ] || { echo "$f: O0 and O2 differ"; exit 1; }
  echo "$f: -O0 == -O2, byte-identical, SHA-256 $a, $(wc -l < "$D/${f}_O2.txt") lines"
done
echo "processor time of shell and of all runs, both levels:"; times
echo "REPLAY OK"
