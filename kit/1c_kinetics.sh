#!/usr/bin/env bash
# Stage 1c -- does the growing front obey the material's growth law?
# Directional solidification of IN625 with nucleation switched off, at three
# front speeds. In steady state the leading dendrite tip must sit at exactly the
# undercooling where the IRF gives that speed -- an answer you can compute by hand.
# Usage:  bash 1c_kinetics.sh      (~5 min)
#         MATERIAL=$PWD/materials/H13.json SPEEDS="0.005 0.0117 0.05" TAG=H13 bash 1c_kinetics.sh
set -euo pipefail
source "$(dirname "$0")/common.sh"
check_binary
MATERIAL=${MATERIAL:-Inconel625.json}
SPEEDS=${SPEEDS:-"0.06 0.2 0.6"}
TAG=${TAG:-}
D=$VAL/01-kinetics${TAG:+_$TAG}; mkdir -p "$D"; cd "$D"
echo "### Stage 1c in $D"

G=500000                     # K/m, same as LLNL's example
NX=${NX:-60}; NZ=${NZ:-400}  # 60 x 60 x 400 um at 1 um cells

RUNS=()
for V in $SPEEDS; do    # front speed R/G in m/s
  R=$(python3 -c "print(round($G*$V))")
  DT=$(python3 -c "print(round(0.02/$V, 6))")   # front moves 0.02 cells per step
  N=kin_V$V
  # Note the two Undercooling fields: ExaCA 2.2.0-dev crashes (segfault after
  # writing the .vtk) if PrintFrontUndercooling is on without them.
  cat > "Inp_$N.json" <<EOF
{
   "SimulationType": "Directional",
   "MaterialFileName": "$MATERIAL",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": 0,
   "Domain": {"CellSize": 1, "TimeStep": $DT, "Nx": $NX, "Ny": $NX, "Nz": $NZ},
   "Nucleation": {"Density": 0, "MeanUndercooling": 5, "StDev": 0.5},
   "TemperatureData": {"G": $G, "R": $R},
   "Substrate": {"SurfaceSiteFraction": 0.08},
   "Printing": {"PathToOutput": "./", "OutputFile": "$N", "PrintBinary": false,
                "PrintExaConstitSize": 0, "PrintFrontUndercooling": true,
                "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation",
                                          "UndercoolingCurrent", "UndercoolingSolidificationStart"]}}
}
EOF
  echo "  V = $V m/s  (G = $G K/m, R = $R K/s, dt = $DT us)"
  run_exaca "$N"
  RUNS+=("${N}_FrontUndercooling.csv:$G:$R")
done

echo
$PY kinetics --material "$MATERIAL" --runs "${RUNS[@]}" | tee compare_kinetics.txt
echo "Saved: $D/compare_kinetics.txt"
