#!/bin/bash
# Step 4 of the register shrink (2026-12-05, the user: "do step 4"): HAD-BALANCE-ARROW, HAD-BUOY-DIAG0, HAD-CEIL-COUNT, print/diagnostic only.
# Byte check, 2 it from scratch, 4 threads, every writer at 2. bin_old = the working tree before the three edits (built from a copy with
# only them undone), bin_new = with them. Expected: only BuoyancyForce in the iteration-0 files changes.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/bc_old && $U OMP_NUM_THREADS=4 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/bc_new && $U OMP_NUM_THREADS=4 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
same=0; tot=0; diffs=""
for f in $S/bc_old/out/*; do [ -f "$f" ] || continue; tot=$((tot+1)); if cmp -s "$f" "$S/bc_new/out/$(basename "$f")"; then same=$((same+1)); else diffs="$diffs $(basename "$f")"; fi; done
echo "bc_new against bc_old: $same / $tot identical; differ:$diffs"
echo "exits: $(cat $S/bc_old/exit) $(cat $S/bc_new/exit)  NaN: $(grep -ciE '\bnan\b' $S/bc_old/run.log) $(grep -ciE '\bnan\b' $S/bc_new/run.log)"
