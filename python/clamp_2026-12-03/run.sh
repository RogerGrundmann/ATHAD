#!/bin/bash
# ATM_SAT_CLAMP_PHASE ported from ATHAD_COND c9b4756, 2026-12-03. Byte check, 2 it from scratch, 4 threads, every writer at 2.
# bc_old = ATHAD HEAD 952cf9d binary (clean build); bc_off = new binary unset (must equal bc_old); bc_s4 = new binary, S4's knobs;
# bc_on = new binary, S4's knobs + ATM_SAT_CLAMP_PHASE=1 (control: must differ from bc_s4).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
X="ATM_SAT_PHASE_AVAIL=1 ATM_RK_MOIST_BASE=1 ATM_MOIST_SMOOTH=2 ATM_C_NO_MERID=1 ATM_CLOUD_NO_MERID=1 ATM_ICE_NO_MERID=1 ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1"
( cd $S/bc_old && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_off && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_s4  && $U $X OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_on  && $U $X ATM_SAT_CLAMP_PHASE=1 OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
cmpd() { same=0; tot=0; for f in $S/$1/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); cmp -s "$f" "$S/$2/out/$(basename "$f")" && same=$((same+1)); done; echo "$2 against $1: $same / $tot identical"; }
cmpd bc_old bc_off; cmpd bc_old bc_on; cmpd bc_s4 bc_on
echo "exits: $(for d in bc_old bc_off bc_s4 bc_on; do echo -n "$d=$(cat $S/$d/exit) "; done)"
echo "NaN lines: $(for d in bc_old bc_off bc_s4 bc_on; do echo -n "$d=$(grep -ciE '\bnan\b' $S/$d/run.log) "; done)"
