#!/bin/bash
# Benchmark (b2), third run: as run_b2.sh (H2O condensation, from (b1)'s end state out_b1/atm.nc) with config_b2t.toml: dx_max 20 K
# (it also clamps AGNI's plateau nudges), easy_start = false, so convection and latent heat are at full strength from step 1.
# (b2s, the same with easy_start = true, was stopped at ~246 steps: no rise, a 4-step cycle at cost 32-60 since step 28.)
# Live progress is in out_b2t/agni.log; run_b2t.log is buffered by Julia until the end.
S=$(dirname "$(readlink -f "$0")"); A=$HOME/src/AGNI
export PATH=$HOME/.juliaup/bin:$PATH RAD_DIR=$A/socrates FC_DIR=$A/fastchem
sed -e "s#\"res/#\"$A/res/#g" -e "s#OUTDIR#$S/out_b2t/#g" -e "s#IODIR#$A/out_athad_b2t/#g" -e "s#NCPATH#$S/out_b1/atm.nc#" $S/config_b2t.toml > $S/run_b2t.toml
mkdir -p $S/out_b2t $A/out_athad_b2t && cd $A && date +%s > $S/b2t.start && julia --project=$A agni.jl $S/run_b2t.toml > $S/run_b2t.log 2>&1; echo $? > $S/b2t.exit; date +%s > $S/b2t.end
rm -f $S/out_b2t/runtime.sf $S/out_b2t/runtime.sf_k
echo "exit $(cat $S/b2t.exit)"; tail -12 $S/out_b2t/agni.log
