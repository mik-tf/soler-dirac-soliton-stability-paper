#!/bin/sh
# Master verification runner for soler-dirac-soliton-stability-paper.
#   sh code/run_all.sh [build_dir]
#   SOLER_REMOTE=<ssh host> sh code/run_all.sh [build_dir]     replay on another machine
#   sh code/run_all.sh --cert <profile|evans|sign0|points> <out_dir>
set -eu
CODE_DIR=$(CDPATH= cd -- "$(dirname "$0")" && pwd)
PAPER_DIR=$(CDPATH= cd -- "$CODE_DIR/.." && pwd)
FLAGS="-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin"

if [ "${1:-}" = "--cert" ]; then
  CERT="${2:?certificate name}"; OUT="${3:?output dir}"; mkdir -p "$OUT"
  case "$CERT" in profile|evans|sign0|points) ;; *) echo "unknown cert: $CERT" >&2; exit 2;; esac
  gcc $FLAGS -O2 -o "$OUT/soler_O2" "$CODE_DIR/soler_cert.c"
  if [ "$CERT" = evans ]; then
    i=0; : > "$OUT/evans.txt"
    while [ $i -le 33 ]; do "$OUT/soler_O2" evans $i >> "$OUT/evans.txt"; i=$((i+1)); done
  else "$OUT/soler_O2" "$CERT" > "$OUT/$CERT.txt"; fi
  exit 0
fi

CLEAN=0
if [ $# -ge 1 ]; then D="$1"; mkdir -p "$D"; else D="$PAPER_DIR/.run_all_build"; CLEAN=1; mkdir -p "$D"; fi
cleanup() { if [ "$CLEAN" -eq 1 ]; then rm -rf "${PAPER_DIR:?}/.run_all_build"; fi; }
trap cleanup EXIT

mpc() { python3 "$CODE_DIR/mpcheck.py" "$PAPER_DIR/results/points.txt" > "$D/mpcheck.txt" || true; }
scan() { python3 "$CODE_DIR/boundary_scan.py" "$PAPER_DIR/results" > "$D/boundary_scan.txt" || true; }
MPC=""; SCAN=""   # stages 4 and 5 run here while the other machine works
if [ -n "${SOLER_REMOTE:-}" ]; then mpc & MPC=$!; scan & SCAN=$!; fi

echo "=== 1. C99 certificates (-O0 == -O2, no FMA, sqrt, x87 or libm) ==="
if [ -n "${SOLER_REMOTE:-}" ]; then
  R=soler_run_all
  ssh "$SOLER_REMOTE" "rm -rf \"\$HOME/$R\" && mkdir -p \"\$HOME/$R/code\" \"\$HOME/$R/out\""
  scp -q "$CODE_DIR"/*.h "$CODE_DIR/soler_cert.c" "$CODE_DIR/replay.sh" "$SOLER_REMOTE:$R/code/"
  ssh "$SOLER_REMOTE" "sh \"\$HOME/$R/code/replay.sh\" \"\$HOME/$R/out\" 8" | tee "$D/replay.log"
  scp -q "$SOLER_REMOTE:$R/out/*_O?.txt" "$D/"
  ssh "$SOLER_REMOTE" "rm -rf \"\$HOME/$R\""
else sh "$CODE_DIR/replay.sh" "$D" 2 | tee "$D/replay.log"; fi
grep -q "REPLAY OK" "$D/replay.log"
[ "$(grep -c 'fma 0 hwsqrt 0 x87 0 libm 0' "$D/replay.log")" = 2 ]
for f in profile evans sign0 points; do
  cmp "$D/${f}_O2.txt" "$D/${f}_O0.txt"; cmp "$D/${f}_O2.txt" "$PAPER_DIR/results/$f.txt"
done
echo "transcripts agree with results/"

echo "=== 2. Theorem assembled from the transcripts ==="
python3 "$CODE_DIR/check_counts.py" "$PAPER_DIR/results"

echo "=== 3. Planted faults ==="
gcc $FLAGS -O2 -o "$D/soler" "$CODE_DIR/soler_cert.c"
# Every fault is paired with a control: the same command on the same data
# without the fault has to pass before the faulty run has to fail.
control() { # arguments
  if ! "$D/soler" "$@" > "$D/control.txt" 2>&1; then echo "CONTROL FAILED $*"; tail -n 1 "$D/control.txt"; exit 1; fi
  echo "CONTROL OK $*"; }
fault() { # number, gate, arguments
  n=$1; g=$2; shift 2; rc=0
  "$D/soler" "-s$n" "$@" > "$D/fault$n.txt" 2>&1 || rc=$?
  if [ $rc -eq 2 ] && grep -q "GATE FAIL $g " "$D/fault$n.txt"; then echo "SABOTAGE OK $n: $g ($*)"
  else echo "SABOTAGE MISSED $n: $g ($*), status $rc"; exit 1; fi; }
c=0
while [ $c -le 33 ]; do
  control profile $c $c; fault 3 krawczyk profile $c $c; fault 4 energy profile $c $c; c=$((c+1))
done
fault 1 krawczyk profile 5 5
fault 6 charge-sign profile 0 0
fault 10 rounding-mode profile 0 0
control profile 5 6; fault 5 glue profile 5 6
control evans 5
fault 7 trivial-zero evans 5
fault 8 trivial-zero evans 5
fault 9 node-match evans 5
fault 12 kappa-branch evans 5
control sign0; fault 11 sign-change sign0
mpcontrol() { # label, transcript, group
  if ! python3 "$CODE_DIR/mpcheck.py" "$2" "$3" > "$D/mpcontrol.txt"; then echo "CONTROL FAILED $1"; exit 1; fi
  echo "CONTROL OK $1: mpcheck"; }
mpfault() { # label, transcript, group
  if python3 "$CODE_DIR/mpcheck.py" "$2" "$3" > "$D/mpfault.txt"; then echo "SABOTAGE MISSED $1"; exit 1; fi
  if grep -q "^VIOLATION" "$D/mpfault.txt"; then echo "SABOTAGE OK $1: mpcheck VIOLATION"
  else echo "SABOTAGE MISSED $1: no VIOLATION line"; exit 1; fi; }
"$D/soler" points > "$D/points_s0.txt"; "$D/soler" -s2 points > "$D/points_s2.txt"
mpcontrol "fresh points" "$D/points_s0.txt" 1; mpfault 2 "$D/points_s2.txt" 1
awk '/^P/ && ++k==2 { $10=$11 } { print }' "$PAPER_DIR/results/points.txt" > "$D/points_t.txt"
mpcontrol "published points" "$PAPER_DIR/results/points.txt" 1; mpfault "tampered enclosure" "$D/points_t.txt" 1

echo "=== 4. 50-digit cross-check ==="
if [ -n "$MPC" ]; then wait "$MPC"; else mpc; fi
if grep VIOLATION "$D/mpcheck.txt"; then exit 1; fi
tail -n 1 "$D/mpcheck.txt" | tee "$D/last.txt"
grep -q " 0 violations" "$D/last.txt"
cmp "$D/mpcheck.txt" "$PAPER_DIR/results/mpcheck.txt"

echo "=== 5. Scan of the edges of the hypotheses ==="
if [ -n "$SCAN" ]; then wait "$SCAN"; else scan; fi
if grep COUNTEREXAMPLE "$D/boundary_scan.txt"; then exit 1; fi
tail -n 1 "$D/boundary_scan.txt"
grep -q " 0 counterexamples" "$D/boundary_scan.txt"
cmp "$D/boundary_scan.txt" "$PAPER_DIR/results/boundary_scan.txt"
echo "CONTROL OK boundary scan: no counterexample"
if python3 "$CODE_DIR/boundary_scan.py" "$PAPER_DIR/results" fault > "$D/scanfault.txt"; then echo "SABOTAGE MISSED boundary scan"; exit 1; fi
if grep -q "^COUNTEREXAMPLE thm" "$D/scanfault.txt"; then echo "SABOTAGE OK boundary scan: wrong turning point gives counterexamples"
else echo "SABOTAGE MISSED boundary scan"; exit 1; fi

echo "=== 6. Printed bounds are rounded outward ==="
python3 "$CODE_DIR/print_audit.py" "$D"

echo "=== 7. SHA-256 ==="
( cd "$PAPER_DIR/results" && sha256sum -c SHA256SUMS )
echo "RUN_ALL OK"
