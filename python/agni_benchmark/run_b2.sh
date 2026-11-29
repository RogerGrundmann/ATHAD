#!/bin/bash
# Benchmark (b2): AGNI's own radiative-convective equilibrium WITH water condensation, surface fixed at ATHAD's 1489.8 K, started from
# (b1)'s end state (out_b1/atm.nc).
S=$(dirname "$(readlink -f "$0")"); A=$HOME/src/AGNI
export PATH=$HOME/.juliaup/bin:$PATH RAD_DIR=$A/socrates FC_DIR=$A/fastchem
sed -e "s#\"res/#\"$A/res/#g" -e "s#OUTDIR#$S/out_b2/#g" -e "s#IODIR#$A/out_athad_b2/#g" -e "s#NCPATH#$S/out_b1/atm.nc#" $S/config_b2.toml > $S/run_b2.toml
mkdir -p $S/out_b2 $A/out_athad_b2 && cd $A && date +%s > $S/b2.start && julia --project=$A agni.jl $S/run_b2.toml > $S/run_b2.log 2>&1; echo $? > $S/b2.exit; date +%s > $S/b2.end
rm -f $S/out_b2/runtime.sf $S/out_b2/runtime.sf_k
