#!/bin/bash
# Benchmark (b2), second run: as run_b2.sh (H2O condensation, from (b1)'s end state out_b1/atm.nc) with config_b2s.toml: dx_max 20 K
# (it also clamps AGNI's plateau nudges), easy_start = true. easy_start begins with convection and latent heat at 0 and raises them
# only when cost*0.1 < atol + rtol*c_max, i.e. cost < ~1.0-1.1 (12 rises to full strength); (b1) never got below 1.986. Step flags:
# "Mr" = raised this step, "M" = still modulating. NO "Mr" = THE RUN HAD NO CONVECTION OR LATENT HEAT AND IS NOT A (b2) RESULT.
S=$(dirname "$(readlink -f "$0")"); A=$HOME/src/AGNI
export PATH=$HOME/.juliaup/bin:$PATH RAD_DIR=$A/socrates FC_DIR=$A/fastchem
sed -e "s#\"res/#\"$A/res/#g" -e "s#OUTDIR#$S/out_b2s/#g" -e "s#IODIR#$A/out_athad_b2s/#g" -e "s#NCPATH#$S/out_b1/atm.nc#" $S/config_b2s.toml > $S/run_b2s.toml
mkdir -p $S/out_b2s $A/out_athad_b2s && cd $A && date +%s > $S/b2s.start && julia --project=$A agni.jl $S/run_b2s.toml > $S/run_b2s.log 2>&1; echo $? > $S/b2s.exit; date +%s > $S/b2s.end
rm -f $S/out_b2s/runtime.sf $S/out_b2s/runtime.sf_k
echo "exit $(cat $S/b2s.exit), easy_start rises (12 = full): $(grep -cE -- '-Mr(-|$)' $S/run_b2s.log), steps still modulating: $(grep -cE -- '-Mr?(-|$)' $S/run_b2s.log)"
