#!/bin/bash
# Benchmark (a): ATHAD's equatorial column through AGNI's non-grey radiation, no solving.
# Needs AGNI in ~/src/AGNI (RAD_DIR, FC_DIR, julia from ~/.juliaup/bin). ~1 min.
S=$(dirname "$(readlink -f "$0")"); A=$HOME/src/AGNI
export PATH=$HOME/.juliaup/bin:$PATH RAD_DIR=$A/socrates FC_DIR=$A/fastchem
python3 $S/make_column.py $S/../run_1000/run.log --iter 500 -o $S/athad_column.csv
sed -e "s#\"res/#\"$A/res/#g" -e "s#OUTDIR#$S/out_a/#g" -e "s#CSVPATH#$S/athad_column.csv#" $S/config_a.toml > $S/run_a.toml
mkdir -p $S/out_a && cd $A && julia --project=$A agni.jl $S/run_a.toml > $S/run_a.log 2>&1
rm -f $S/out_a/runtime.sf $S/out_a/runtime.sf_k          # a 51 MB copy of the spectral file; not kept
