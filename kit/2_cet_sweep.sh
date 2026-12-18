#!/usr/bin/env bash
# Stage 2 -- does ExaCA put the columnar-to-equiaxed transition where theory says?
# Directional solidification of IN625 at a fixed front speed V, sweeping the
# thermal gradient G. Each run gives the equiaxed volume fraction (grains with
# height < 2 x width) in the steady part of the column, compared with the
# Hunt / Gaumann criterion evaluated with the SAME nucleation settings.
#
# Usage:  bash 2_cet_sweep.sh A        sweep A: N0 = 1e15 m^-3      (~45 min)
#         bash 2_cet_sweep.sh B        sweep B: N0 = 1.25e14 m^-3   (~45 min)
#         SEEDS="0 1 2" bash 2_cet_sweep.sh A    repeat each point with 3 seeds
#         bash 2_cet_sweep.sh compare  table + plot from whatever has finished
# A alone tests where the transition is. A and B together test how it moves
# when N0 changes by 8x -- theory says G shifts by exactly 2x.
set -euo pipefail
source "$(dirname "$0")/common.sh"
D=$VAL/02-cet; mkdir -p "$D"

compare () {
  cd "$D"
  folders=(); for s in sweepA sweepB; do [[ -d $s ]] && folders+=("$s"); done
  $PY cet --folders "${folders[@]}" --plot cet_comparison.png | tee compare_cet.txt
  echo "Saved: $D/compare_cet.txt and $D/cet_comparison.png"
}

case ${1:-} in
  A) DENS=1000; GLIST="5e5 1e6 2e6 4e6 8e6 1.6e7" ;;
  B) DENS=125;  GLIST="2.5e5 5e5 1e6 2e6 4e6 8e6" ;;
  compare) compare; exit 0 ;;
  *) echo "usage: bash 2_cet_sweep.sh A | B | compare" >&2; exit 1 ;;
esac
check_binary

V=${V:-0.2}                    # front speed R/G, m/s  -> IRF tip undercooling 34.75 K
NX=${NX:-100}; NZ=${NZ:-300}   # 100 x 100 x 300 um at 1 um cells (3 M cells)
SEEDS=${SEEDS:-0}
S=$D/sweep$1; mkdir -p "$S"; cd "$S"
echo "### Stage 2, sweep $1 in $S  (Density $DENS, V = $V m/s, seeds: $SEEDS)"

# Steady-state window: upper half of the column, away from the top surface.
cat > AnalyzeCET.json <<EOF
{
  "Regions": {
    "Steady": {"units": "cells", "xBounds": [2, $((NX-3))], "yBounds": [2, $((NX-3))],
               "zBounds": [$((NZ/2)), $((NZ-15))], "printExaConstit": false,
               "printAvgStats": ["GrainTypeFractions", "Misorientation", "Size"]}
  }
}
EOF

for G in $GLIST; do
  # R = G*V. Time step: the smaller of (front moves 0.02 cells per step) and
  # (cells cool 0.1 K per step), so nucleation timing is resolved at high R.
  read -r R DT GT < <(python3 -c "
G=float('$G'); V=$V; R=G*V
dt=min(0.02e-6/V, 0.1/R)*1e6
print(round(R), round(dt,6), f'{G:.3g}'.replace('+0','').replace('+',''))")
  for SEED in $SEEDS; do
    N=G${GT}_s$SEED
    cat > "Inp_$N.json" <<EOF
{
   "SimulationType": "Directional",
   "MaterialFileName": "Inconel625.json",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": $SEED,
   "Domain": {"CellSize": 1, "TimeStep": $DT, "Nx": $NX, "Ny": $NX, "Nz": $NZ},
   "Nucleation": {"Density": $DENS, "MeanUndercooling": 5, "StDev": 0.5},
   "TemperatureData": {"G": $G, "R": $R},
   "Substrate": {"SurfaceSiteFraction": 0.08},
   "Printing": {"PathToOutput": "./", "OutputFile": "$N", "PrintBinary": false,
                "PrintExaConstitSize": 0,
                "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation"]}}
}
EOF
    echo "  G = $G K/m, R = $R K/s, dt = $DT us, seed $SEED"
    run_exaca "$N"
    [[ -f log_analysis_$N.txt && ${FORCE:-0} != 1 ]] || run_analysis AnalyzeCET.json "$N"
    # Equiaxed = grains whose height is under twice their width. Counting
    # "nucleated" grains instead overstates it: at high G, well-aligned nuclei
    # take over the columnar front and grow as columns.
    [[ -f shape_$N.txt && ${FORCE:-0} != 1 ]] || \
      $PY shape "$N.vtk" --z0 $((NZ/2)) --z1 $((NZ-15)) --margin 2 > "shape_$N.txt"
    grep -oP "equiaxed volume fraction \K[\d.]+" "shape_$N.txt" | sed 's/^/      equiaxed fraction /'
  done
done

echo
compare
