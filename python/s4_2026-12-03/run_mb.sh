#!/bin/bash
# 2026-12-03: attribute S4's water loss (user: after COND finishes). MB = S4's settings + ATM_MOIST_BUDGET=1 (print-only: the water change after
# every part of the moist block), 40 it from scratch, 24 threads, same binary as S4. No slices (checkpoint 1000).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
( cd $S/MB && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 ATM_MOIST_BUDGET=1 OMP_NUM_THREADS=24 $X $S/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "MB exit=$(cat $S/MB/exit), $(( $(cat $S/MB/end) - $(cat $S/MB/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/MB/run.log)"
