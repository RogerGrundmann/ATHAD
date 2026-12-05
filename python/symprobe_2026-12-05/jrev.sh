#!/bin/bash
# HAD-NS-ASYM test (2026-12-05): 1 iteration from scratch, 4 threads, ATM_SYM_PROBE=1, j sweep of the RK4 forward (default)
# vs reversed (ATM_RK_JREV=1). If the in-place cell-local RK4's sweep direction breaks the symmetry, the RK4 stage's signed
# asymmetry flips sign at the same places.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/fwd && $U OMP_NUM_THREADS=4 ATM_SYM_PROBE=1 $S/bin config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/rev && $U OMP_NUM_THREADS=4 ATM_SYM_PROBE=1 ATM_RK_JREV=1 $S/bin config.xml > run.log 2>&1; echo $? > exit ) &
wait
for a in fwd rev; do echo "== $a exit $(cat $S/$a/exit)"; grep "\[sym probe\]" $S/$a/run.log | grep -E "bcSolidGround|RK4 " | sed 's/      \[sym probe\] //' | cut -c1-260; done
