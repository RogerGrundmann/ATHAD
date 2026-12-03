#!/bin/bash
# 2026-12-03: confirm the attribution of S4's water loss. MK = MB (S4's settings + ATM_MOIST_BUDGET=1, 40 it, 24 threads, same binary)
# + ATM_SAT_KEEP_COLD=1 (default 0 in ATHAD): no cold fade and no cold_delete in SaturationAdjustment.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1"
( cd $S/MK && date +%s > start && $U ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1 ATM_PROGNOSTIC_T=0 ATM_MOIST_BUDGET=1 ATM_SAT_KEEP_COLD=1 OMP_NUM_THREADS=24 $X $S/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "MK exit=$(cat $S/MK/exit), $(( $(cat $S/MK/end) - $(cat $S/MK/start) )) s, NaN lines $(grep -ciE '\bnan\b' $S/MK/run.log)"
