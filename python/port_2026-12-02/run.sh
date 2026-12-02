#!/bin/bash
# Port of ATM_SAT_KEEP_COLD and the water probes from ATHAD_PERID (via ATHAD_COND 3e7ae19), 2026-12-02; all default 0 in ATHAD.
# Byte check, 2 it from scratch, 4 threads, every writer at 2: bc_old = HEAD a2541c1's binary; bc_new = new binary unset (must
# equal bc_old); bc_probe = every probe on (print-only: must equal); bc_cold = ATM_SAT_KEEP_COLD=1 (the control: must differ).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
PR="ATM_CLOUD_PROBE=1 ATM_CLOUD_PROBE_I=32 ATM_CLOUD_PROBE_K=87 ATM_RATE_PROBE=1 ATM_RATE_PROBE_I=31 ATM_MOIST_BUDGET=1 ATM_RK_CLIP_DIAG=1 ATM_WATER_PROBE=1"
( cd $S/bc_old   && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_new   && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_probe && $U $PR OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_cold  && $U ATM_SAT_KEEP_COLD=1 OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
for n in bc_new bc_probe bc_cold; do same=0; tot=0
  for f in $S/bc_old/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); cmp -s "$f" "$S/$n/out/$(basename "$f")" && same=$((same+1)); done
  echo "$n against bc_old: $same / $tot identical ($(ls $S/$n/out | wc -l) files in $n)"; done
echo "exits: $(for d in bc_old bc_new bc_probe bc_cold; do echo -n "$d=$(cat $S/$d/exit) "; done)"
echo "NaN lines: $(for d in bc_old bc_new bc_probe bc_cold; do echo -n "$d=$(grep -ciE '\bnan\b' $S/$d/run.log) "; done)"
for p in '\[cloud probe\]' '\[rate probe\]' '\[moist budget\]' '\[rk clip\]' 'waterVapourEvaporation' '\[precip cap\]'; do echo "$p lines in bc_probe: $(grep -c "$p" $S/bc_probe/run.log)"; done
