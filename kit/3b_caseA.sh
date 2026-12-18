#!/usr/bin/env bash
# Stage 3b -- reproduce Kanak et al.'s NIST AMB2018-02 Case A result (137.9 W, 400 mm/s)
# and compare our MRD with the numbers in his paper.
# 1. calibrate an analytical (Eagar-Tsai) heat source to NIST's measured melt pool
# 2. write the temperature history directly on the 2.5 um ExaCA grid
# 3. run ExaCA with the stock Inconel625.json
# 4. misorientation distribution, for comparison with the measured EBSD
#
# WIDTH and DEPTH have no defaults: they must be the measured Case A pool that
# Kanak et al. calibrated to (from his paper). The beam radius is fitted by default;
# NIST's corrected AMMT spot (D4sigma 170 um) is a 1/e^2 radius of 85 um.
#   WIDTH=... DEPTH=... bash 3b_caseA.sh
#   FIT_RADIUS=0 RADIUS=50 WIDTH=... bash 3b_caseA.sh   keep a fixed radius, fit the width only
set -euo pipefail
source "$(dirname "$0")/common.sh"
check_binary

POWER=${POWER:-137.9}       # W
SPEED=${SPEED:-0.4}         # m/s
RADIUS=${RADIUS:-85}        # um, 1/e^2 beam radius (start value when fitted)
: "${WIDTH:?set WIDTH=<measured Case A pool width, um> (from Kanak et al.)}"
: "${DEPTH:?set DEPTH=<measured Case A pool depth, um> (from Kanak et al.)}"
FIT_RADIUS=${FIT_RADIUS:-1}
PROPS=${PROPS:-$KIT/IN625_props.json}
CELL=${CELL:-1.25}; LENGTH=${LENGTH:-500}
DENSITY=${DENSITY:-1000}; DTN=${DTN:-5}; GRAIN=${GRAIN:-8.3}   # Kanak Table 1
NAME=${RUN_NAME:-caseA}   # not $NAME: WSL sets NAME to the computer name
SUF=""; [[ $NAME != caseA ]] && SUF="_$NAME"   # keep extra runs from overwriting the main results

D=$VAL/03-ambench/caseA; mkdir -p "$D"; cd "$D"
echo "### Stage 3b (Case A, Kanak et al.) in $D"
grep -q PLACEHOLDER "$PROPS" && echo "  WARNING: $PROPS still holds placeholder properties"

echo "--- 1. calibrate the heat source"
if [[ $FIT_RADIUS == 1 ]]; then
  python3 "$KIT/thermal_field.py" calibrate --props "$PROPS" --power "$POWER" --speed "$SPEED" \
      --beam-radius "$RADIUS" --target-width "$WIDTH" --target-depth "$DEPTH" | tee calibrate.txt
else
  python3 "$KIT/thermal_field.py" calibrate --props "$PROPS" --power "$POWER" --speed "$SPEED" \
      --beam-radius "$RADIUS" --target-width "$WIDTH" | tee calibrate.txt
  python3 - "$DEPTH" <<'PY' | tee -a calibrate.txt
import re, sys
t = open("calibrate.txt").read()
d = float(re.search(r"melt pool depth\s+([\d.]+)", t).group(1)); D = float(sys.argv[1])
print(f"  depth check: model {d:.1f} um vs measured {D:.1f} um ({100*(d-D)/D:+.1f}%)"
      "   -- if far off, rerun with FIT_RADIUS=1")
PY
fi
read -r ETA R0 < <(grep -oP "CALIBRATED absorptivity \K[\d.]+ beam_radius_um [\d.]+" calibrate.txt \
                   | sed 's/ beam_radius_um / /')

echo "--- 2. temperature history on the ${CELL} um grid"
python3 "$KIT/thermal_field.py" write --props "$PROPS" --power "$POWER" --speed "$SPEED" \
    --absorptivity "$ETA" --beam-radius "$R0" --cell "$CELL" --length "$LENGTH" \
    -o "${NAME}.catemp" | tee write.txt
DT=$(grep -oP "SUGGESTED_TIMESTEP_US \K[\d.eE+-]+" write.txt)
read -r YLO YHI < <(grep -oP "DOMAIN_YREGION_M \K.*" write.txt)
ZB=$(grep -oP "DOMAIN_ZBOTTOM_M \K.*" write.txt)

echo "--- 3. ExaCA (time step $DT us)"
cat > "Inp_${NAME}.json" <<EOF
{
   "SimulationType": "FromFile",
   "MaterialFileName": "Inconel625.json",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": ${SEED:-0},
   "Domain": {"CellSize": $CELL, "TimeStep": $DT, "NumberOfLayers": 1, "LayerOffset": 0},
   "Nucleation": {"Density": $DENSITY, "MeanUndercooling": $DTN, "StDev": 0.5},
   "TemperatureData": {"LayerwiseTempRead": false, "TemperatureFiles": ["${NAME}.catemp"],
                       "YRegion": [$YLO, $YHI]},
   "Substrate": {"MeanBaseplateGrainSize": $GRAIN, "BaseplateTopZ": 0.0, "BaseplateBottomZ": $ZB},
   "Printing": {"PathToOutput": "./", "OutputFile": "$NAME", "PrintBinary": false, "PrintExaConstitSize": 0,
                "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation"]}}
}
EOF
FORCE=1 run_exaca "$NAME"
grep -E "Domain size|nucleated grains is" "log_${NAME}.txt" | sed 's/^/  /'

echo "--- 4. misorientation distribution"
$PY mrd "${NAME}.vtk" "${NAME}_Misorientations.vtk" --plot "${NAME}_mrd.png" | tee "compare_mrd$SUF.txt"
echo "Saved: $D/compare_mrd$SUF.txt and $D/${NAME}_mrd.png"
echo "--- 5. grain-boundary misorientation distribution, as plotted in Kanak et al. Fig. 3f"
$PY gbmd "${NAME}.vtk" --plot "${NAME}_gbmd.png" | tee "compare_gbmd$SUF.txt" | tail -3
echo "Saved: $D/compare_gbmd$SUF.txt and $D/${NAME}_gbmd.png"
