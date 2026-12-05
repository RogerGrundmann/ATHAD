#!/bin/bash
# ATM_RK_TRUE=1: does it fix HAD-NS-ASYM? sym: 3 it, 4 thr, ATM_SYM_PROBE=3 (RK4 stage should stay at round-off).
# t4 / t8: 3 it at 4 and 8 threads, outputs compared byte for byte (thread independence, up to reduction order).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/sym && $U OMP_NUM_THREADS=4 ATM_RK_TRUE=1 ATM_SYM_PROBE=3 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/t4  && $U OMP_NUM_THREADS=4 ATM_RK_TRUE=1 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/t8  && $U OMP_NUM_THREADS=8 ATM_RK_TRUE=1 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait
grep "\[sym probe\]" $S/sym/run.log | grep -E " RK4 |end of iteration" | sed 's/      \[sym probe\] //' | cut -c1-250
same=0; tot=0; for f in $S/t4/out/*; do tot=$((tot+1)); cmp -s "$f" "$S/t8/out/$(basename $f)" && same=$((same+1)); done; echo "t8 vs t4: $same / $tot identical"
python3 $S/../cmp_extrema.py $S/t4 $S/t8 | head -12
