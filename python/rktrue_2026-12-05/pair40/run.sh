#!/bin/bash
# ATM_RK_TRUE 40-iteration pair (2026-12-05, the user: "run the 40-iteration pair"). step2's config (repo defaults, panorama and restarts
# off), from scratch, 24 threads, sequential, binary = rktrue_2026-12-05/bin_new (HEAD c88824f + ATM_SYM_PROBE / ATM_RK_JREV / ATM_RK_TRUE,
# all off unless set). def = default branch, rk = ATM_RK_TRUE=1. Noise floor of the default at 24 threads: step2 base1/base2 (12-04).
S=$(dirname "$(readlink -f "$0")")
U="env"; for v in $(env | grep -oE '^(ATM|ATOM)_[A-Z0-9_]+'); do U="$U -u $v"; done
run() { ( cd $S/$1 && date +%s > start && $U OMP_NUM_THREADS=24 $2 $S/../bin_new config.xml > run.log 2>&1; echo $? > exit; date +%s > end ); }
run def ""
run rk "ATM_RK_TRUE=1"
for a in def rk; do echo "$a exit $(cat $S/$a/exit) wall $(( $(cat $S/$a/end) - $(cat $S/$a/start) )) s NaN $(grep -ciE '\bnan\b' $S/$a/run.log)"; done
