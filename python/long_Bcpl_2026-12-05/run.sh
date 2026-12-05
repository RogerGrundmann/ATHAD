#!/bin/bash
# 2026-12-05, the user ("option 1"): rerun of long_B_2026-12-04 from scratch with the coupled ground, so the
# iteration-1000 picture (doc/family_phase_B1000_*) has no 330 K ground/air gap. Leg 1 ran without ATM_SFC_COUPLE:
# the default Newton surface step cooled the equator ground 1500 -> 1132 K under ~1461 K air (HAD-SURF-BC, T0 of 11-28).
# Same binary and config as leg 1 except nm = 1000; ATM_SFC_LDOWN=1 is the default. Restart dump + panorama/sphere/
# cloudview at 1000.
D=$(dirname "$(readlink -f "$0")")
cd $D && date +%s > start && env OMP_NUM_THREADS=24 ATM_PROGNOSTIC_T=1 ATM_SFC_COUPLE=1 ATM_SFC_ACCEL=1e4 ./bin config.xml > run.log 2>&1; echo $? > exit; date +%s > end
