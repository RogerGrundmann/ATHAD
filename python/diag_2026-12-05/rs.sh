#!/bin/bash
# 10 iterations from long_B leg 1's restart at 1000 (free T, vapour on the 1 - co2 ceiling, lid eps ~0.88), old vs new binary,
# 8 threads each, leg 1's settings (ATM_PROGNOSTIC_T=1, no ATM_SFC_COUPLE): checks the new print lines, physics must not change.
S=$(dirname "$(readlink -f "$0")")
( cd $S/rs_old && env OMP_NUM_THREADS=8 ATM_PROGNOSTIC_T=1 $S/bin_old config.xml > run.log 2>&1; echo $? > exit ) &
( cd $S/rs_new && env OMP_NUM_THREADS=8 ATM_PROGNOSTIC_T=1 $S/bin_new config.xml > run.log 2>&1; echo $? > exit ) &
wait; echo "exits $(cat $S/rs_old/exit) $(cat $S/rs_new/exit)"
