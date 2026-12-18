#!/usr/bin/env bash
# Stage 1b -- is the time step small enough, and how noisy is one run?
# Runs the 25 um E1 slab four times: baseline time step, half time step, and two
# more random seeds at the baseline step. Reuses any run it finds already done.
# Usage:  bash 1b_convergence.sh      (~50 min new, ~0 min if the Oct runs survive)
set -euo pipefail
source "$(dirname "$0")/common.sh"
check_binary

RESAMPLER=${RESAMPLER:-$HOME/exaca-runs/resample_exaca.py}
SOURCE_CSV=${SOURCE_CSV:-$HOME/exaca-runs/exaca_E1_slab_x14-16mm.csv}
CELL=${CELL:-25}; DT_BASE=${DT_BASE:-2}; DT_HALF=${DT_HALF:-1}
D=$VAL/01-reference/convergence; mkdir -p "$D"; cd "$D"
echo "### Stage 1b in $D  (cell $CELL um, dt $DT_BASE vs $DT_HALF us)"

[[ -f $EXACA_PREFIX/share/ExaCA/Al5Mg.json ]] || { echo "Al5Mg.json missing from $EXACA_PREFIX/share/ExaCA" >&2; exit 1; }
if [[ ! -f slab_${CELL}um.catemp ]]; then
  python3 "$RESAMPLER" "$SOURCE_CSV" --cell-size "$CELL" --time-step "$DT_BASE" -o "slab_${CELL}um.catemp"
fi

write_input () {   # $1 time step (us)  $2 output name  $3 seed
cat > "Inp_$2.json" <<EOF
{
   "SimulationType": "FromFile",
   "MaterialFileName": "Al5Mg.json",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": $3,
   "Domain": {"CellSize": $CELL, "TimeStep": $1, "NumberOfLayers": 1, "LayerOffset": 0},
   "Nucleation": {"Density": 0.0156, "MeanUndercooling": 5, "StDev": 0.5},
   "TemperatureData": {"LayerwiseTempRead": false, "TemperatureFiles": ["slab_${CELL}um.catemp"]},
   "Substrate": {"MeanBaseplateGrainSize": $CELL, "BaseplateTopZ": 0.0},
   "Printing": {"PathToOutput": "./", "OutputFile": "$2", "PrintBinary": false, "PrintExaConstitSize": 0,
                "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation"]}}
}
EOF
}
# Same names as the October runs, so those results are reused if still present.
write_input "$DT_BASE" "dt${DT_BASE}us" 0
write_input "$DT_HALF" "dt${DT_HALF}us" 0
write_input "$DT_BASE" seed1 1
write_input "$DT_BASE" seed2 2

# Analysis region: only cells inside the fully melted part of the slab.
# Coarse z levels -0.75, -0.25, +0.25 mm melted in all 16 of their cells; with
# ratio r = 500/CELL fine cells per coarse cell they are fine z = r .. 4r-1.
read -r XLO XHI ZLO ZHI < <(python3 -c "
r=round(500/$CELL); n=4*r; m=max(1,round(0.05*n)); k=max(1,r//10)
print(m, n-1-m, r+k, 4*r-1-k)")
cat > AnalyzeSlab.json <<EOF
{
  "Regions": {
    "MeltedVolume": {"units": "cells", "xBounds": [$XLO, $XHI], "yBounds": [$XLO, $XHI],
                     "zBounds": [$ZLO, $ZHI], "printExaConstit": false,
                     "printAvgStats": ["GrainTypeFractions", "Misorientation", "Size"]}
  }
}
EOF

for n in "dt${DT_BASE}us" "dt${DT_HALF}us" seed1 seed2; do
  run_exaca "$n"
  [[ -f log_analysis_$n.txt && ${FORCE:-0} != 1 ]] || run_analysis AnalyzeSlab.json "$n"
done

echo
$PY convergence --base "log_analysis_dt${DT_BASE}us.txt" --half "log_analysis_dt${DT_HALF}us.txt" \
                --seeds log_analysis_seed1.txt log_analysis_seed2.txt | tee compare_convergence.txt
echo "Saved: $D/compare_convergence.txt"
