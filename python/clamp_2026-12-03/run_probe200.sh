#!/bin/bash
# 2026-12-03 (user: "run the 200 iteration pair"): the 40-it pair PA/PB was too short -- in S4 the signature (levels 34-35,
# cloud water at 63-86 % of ice saturation) appears from it 150. QA = S4's settings, QB = QA + ATM_SAT_CLAMP_PHASE=1;
# 12 threads each, side by side, new binary.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1 ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0"
PR="ATM_CLOUD_PROBE=1 ATM_CLOUD_PROBE_I=32 ATM_CLOUD_PROBE_K=87"
( cd $S/QA && date +%s > start && $U OMP_NUM_THREADS=12 $X $PR $S/bin_new config.xml > run.log 2>&1; echo $? > exit; date +%s > end ) &
( cd $S/QB && date +%s > start && $U OMP_NUM_THREADS=12 $X $PR ATM_SAT_CLAMP_PHASE=1 $S/bin_new config.xml > run.log 2>&1; echo $? > exit; date +%s > end ) &
wait
for a in QA QB; do echo "$a exit=$(cat $S/$a/exit), $(( $(cat $S/$a/end) - $(cat $S/$a/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/$a/run.log)"; done
