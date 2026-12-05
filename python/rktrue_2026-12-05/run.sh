#!/bin/bash
# ATM_RK_TRUE (2026-12-05, the user: "write the true RK4 behind a default-off switch"). Byte check, 2 it from scratch, 4 threads,
# every writer at 2: bin_old = HEAD 7342d81, bin_new = with ATM_SYM_PROBE, ATM_RK_JREV and ATM_RK_TRUE (all off) -> bc_off must equal
# bc_old; bc_on = bin_new with ATM_RK_TRUE=1 (control: must differ, no NaN).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/bc_old && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_off && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_on  && $U OMP_NUM_THREADS=4 ATM_RK_TRUE=1 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
for b in bc_off bc_on; do same=0; tot=0; diffs=""
for f in $S/bc_old/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); if cmp -s "$f" "$S/$b/out/$(basename "$f")"; then same=$((same+1)); else diffs="$diffs $(basename "$f")"; fi; done
echo "$b against bc_old: $same / $tot identical; differ:$diffs"; done
echo "exits: $(cat $S/bc_old/exit) $(cat $S/bc_off/exit) $(cat $S/bc_on/exit)  NaN: $(grep -ciE '\bnan\b' $S/bc_on/run.log)"
grep "solveRungeKutta_Atmosphere_Turb$" -B0 $S/bc_off/run.log | head -0; grep "seconds for solveRungeKutta" $S/bc_off/run.log | tail -1; grep "seconds for solveRungeKutta" $S/bc_on/run.log | tail -1
