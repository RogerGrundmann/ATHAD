#!/bin/bash
# 2026-12-05, the user: the 1-thread arm replaced by 12 threads (cheaper; reduction order acts on scalars applied to both
# hemispheres alike, so thread count either matters at 12 already or not at all). Waits for the 24-thread arm of run.sh,
# then runs 12 threads, then compares the full-field N-S asymmetry of Psi.
S=$(dirname "$(readlink -f "$0")")
while [ ! -f $S/t24/exit ]; do sleep 20; done
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
( cd $S/t12 && date +%s > start && $U OMP_NUM_THREADS=12 $S/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
echo "exits: t24=$(cat $S/t24/exit) t12=$(cat $S/t12/exit)   wall: t24 $(( $(cat $S/t24/end) - $(cat $S/t24/start) )) s, t12 $(( $(cat $S/t12/end) - $(cat $S/t12/start) )) s"
python3 -I $S/../nsasym.py $S/t24/out $S/t12/out
