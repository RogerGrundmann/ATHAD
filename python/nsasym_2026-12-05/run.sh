#!/bin/bash
# HAD-NS-ASYM (2026-12-05, the user: "do HAD-NS-ASYM, 1 thread vs 24"). Same binary (HEAD 95cbcd9), repo defaults, 40 it from
# scratch, Psi CSV every 10 it, panorama off. 24 threads first, then 1 thread, one after the other on an idle machine.
# If the full-field N-S asymmetry grows the same at 1 thread, OpenMP reduction order is not its cause.
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
for n in 24; do   # 1-thread arm replaced by run12.sh (12 threads), 2026-12-05
  ( cd $S/t$n && date +%s > start && $U OMP_NUM_THREADS=$n $S/bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end )
done
python3 -I $S/../nsasym.py $S/t24/out $S/t1/out
