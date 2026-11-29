#!/bin/bash
# Benchmark (b1): AGNI's own dry radiative-convective equilibrium, surface fixed at ATHAD's 1489.8 K, started from
# ATHAD's column. Scratch files in ~/src/AGNI/out_athad_b1 (outside SynologyDrive).
S=$(dirname "$(readlink -f "$0")"); A=$HOME/src/AGNI
export PATH=$HOME/.juliaup/bin:$PATH RAD_DIR=$A/socrates FC_DIR=$A/fastchem
sed -e "s#\"res/#\"$A/res/#g" -e "s#OUTDIR#$S/out_b1/#g" -e "s#IODIR#$A/out_athad_b1/#g" -e "s#CSVPATH#$S/athad_column.csv#" $S/config_b1.toml > $S/run_b1.toml
mkdir -p $S/out_b1 $A/out_athad_b1 && cd $A && date +%s > $S/out_b1/start && julia --project=$A agni.jl $S/run_b1.toml > $S/run_b1.log 2>&1; echo $? > $S/out_b1/exit; date +%s > $S/out_b1/end
rm -f $S/out_b1/runtime.sf $S/out_b1/runtime.sf_k
