#!/usr/bin/env bash
# Stage 3a -- does ExaCA match real metal? NIST AMB2018-02 Case B (195 W, 800 mm/s),
# compared against NIST's own raw EBSD map of a Case B track cross-section.
#
#   1. read the EBSD map: melt-pool width/depth (NIST's boundary), substrate grain
#      size, and the grain/texture statistics inside the pool
#   2. calibrate an Eagar-Tsai heat source to that measured width and depth
#   3. write the temperature history on the ExaCA grid, for each cell size in CELLS
#   4. run ExaCA
#   5. measure the same statistics on 25 ExaCA cross-sections and test whether the
#      EBSD values sit inside ExaCA's section-to-section scatter
#
#   bash 3a_caseB.sh                     cell sizes 1.25 and 0.625 um (~1 + ~10 min on 12 threads)
#   CELLS="1.25" bash 3a_caseB.sh        one cell size only
#   GRAIN=20 NAME_TAG=g20 bash 3a_caseB.sh   substrate grain size sensitivity
set -euo pipefail
source "$(dirname "$0")/common.sh"
check_binary

D=$VAL/03-ambench; mkdir -p "$D/caseB"; cd "$D/caseB"
CTF=${CTF:-$D/nist/ebsd/shared EBSD data/High resolution Map Data 3.ctf}
BOUNDARY=$KIT/AMB2018-02_CaseB_boundary.csv
POWER=${POWER:-179.2}      # W   AMMT Case B, true power (Lane et al. 2020)
SPEED=${SPEED:-0.8}        # m/s
RADIUS=${RADIUS:-85}       # um  AMMT 1/e^2 radius (D4sigma 170 um); start value, refitted
WIDTH=${WIDTH:-123}        # um  Lane et al. 2020 Table 4, AMMT-B class mean (+-1.9)
DEPTH=${DEPTH:-36}         # um  Lane et al. 2020 Table 4, AMMT-B class mean (+-0.6)
# USE_EBSD_POOL=1 calibrates to the pool measured on the EBSD map instead (sensitivity check)
PROPS=${PROPS:-$KIT/IN625_props.json}
CELLS=${CELLS:-1.25 0.625}
LENGTH=${LENGTH:-500}
DENSITY=${DENSITY:-1000}; DTN=${DTN:-5}; GRAIN=${GRAIN:-8.3}   # Kanak et al. Table 1
TAG=${NAME_TAG:-}
echo "### Stage 3a (NIST Case B vs EBSD) in $PWD"
[[ -f $CTF ]] || { echo "STOP: EBSD file not found: $CTF" >&2; exit 1; }
grep -q PLACEHOLDER "$PROPS" && echo "  NOTE: $PROPS holds placeholder properties (see runbook)"

echo "--- 1. measured values from the EBSD map"
if [[ ! -f ebsd_caseB.json || ${FORCE:-0} == 1 ]]; then
  $PY ebsd "$CTF" "$BOUNDARY" --out ebsd_caseB.json --plot ebsd_caseB.png | tee ebsd_caseB.txt
else
  echo "  reusing ebsd_caseB.json"
fi
if [[ ${USE_EBSD_POOL:-0} == 1 ]]; then
  read -r WIDTH DEPTH < <(python3 -c "import json; d=json.load(open('ebsd_caseB.json')); print(round(d['width_um'],1), round(d['depth_um'],1))")
  TAG=${TAG:-ebsdpool}
fi
echo "  target pool: width $WIDTH um, depth $DEPTH um"

echo "--- 2. calibrate the heat source (absorptivity and beam radius)"
CAL=calibrate${TAG:+_$TAG}.txt
if [[ ! -f $CAL || ${FORCE:-0} == 1 ]]; then
  python3 "$KIT/thermal_field.py" calibrate --props "$PROPS" --power "$POWER" --speed "$SPEED" \
      --beam-radius "$RADIUS" --target-width "$WIDTH" --target-depth "$DEPTH" | tee "$CAL" | tail -8
else
  echo "  reusing $CAL"; tail -3 "$CAL"
fi
read -r ETA R0 < <(grep -oP "CALIBRATED absorptivity \K[\d.]+ beam_radius_um [\d.]+" "$CAL" \
                   | sed 's/ beam_radius_um / /')

for CELL in $CELLS; do
  NAME=caseB${TAG:+_$TAG}_c$CELL
  echo "--- 3. temperature history, cell $CELL um  ($NAME)"
  if [[ ! -f $NAME.vtk || ${FORCE:-0} == 1 ]]; then
    python3 "$KIT/thermal_field.py" write --props "$PROPS" --power "$POWER" --speed "$SPEED" \
        --absorptivity "$ETA" --beam-radius "$R0" --cell "$CELL" --length "$LENGTH" \
        -o "$NAME.catemp" > "write_$NAME.txt"
    grep -E "domain|records" "write_$NAME.txt" | sed 's/^/  /'
  fi
  DT=$(grep -oP "SUGGESTED_TIMESTEP_US \K[\d.eE+-]+" "write_$NAME.txt")
  read -r YLO YHI < <(grep -oP "DOMAIN_YREGION_M \K.*" "write_$NAME.txt")
  ZB=$(grep -oP "DOMAIN_ZBOTTOM_M \K.*" "write_$NAME.txt")
  cat > "Inp_$NAME.json" <<EOF
{
   "SimulationType": "FromFile",
   "MaterialFileName": "Inconel625.json",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": ${SEED:-0},
   "Domain": {"CellSize": $CELL, "TimeStep": $DT, "NumberOfLayers": 1, "LayerOffset": 0},
   "Nucleation": {"Density": $DENSITY, "MeanUndercooling": $DTN, "StDev": 0.5},
   "TemperatureData": {"LayerwiseTempRead": false, "TemperatureFiles": ["$NAME.catemp"],
                       "YRegion": [$YLO, $YHI]},
   "Substrate": {"MeanBaseplateGrainSize": $GRAIN, "BaseplateTopZ": 0.0, "BaseplateBottomZ": $ZB},
   "Printing": {"PathToOutput": "./", "OutputFile": "$NAME", "PrintBinary": false, "PrintExaConstitSize": 0,
                "Interlayer": {"Fields": ["GrainID", "LayerID", "GrainMisorientation"]}}
}
EOF
  echo "--- 4. ExaCA, cell $CELL um, time step $DT us"
  run_exaca "$NAME"
  rm -f "$NAME.catemp"            # large and cheap to rewrite
  echo "--- 5. ExaCA cross-sections vs EBSD, cell $CELL um"
  $PY section "$NAME.vtk" "${NAME}_Misorientations.vtk" --ebsd ebsd_caseB.json --cell "$CELL" \
      --plot "${NAME}_mrd.png" > "compare_$NAME.txt"
  sed -n '/^EXACA/,/^$/p;/^TESTS/,$p' "compare_$NAME.txt"
done

echo
echo "=== resolution check: ExaCA mean over sections, per cell size (EBSD in the last column)"
python3 - $CELLS <<PY
import re, sys, json
E = json.load(open("ebsd_caseB.json"))
keys = [("grains per 1000 um2 of pool", "grains_per_1000um2"), ("mean grain area (um2)", "mean_grain_area_um2"),
        ("median aspect ratio", "median_aspect"), ("median tilt of long axis from vertical (deg)", "median_tilt_deg"),
        ("equiaxed area fraction (aspect < 2)", "equiaxed_area_fraction"),
        ("area in grains rooted below, same section", "epitaxial_area_fraction")]
cells = sys.argv[1:]
rows = {}
for c in cells:
    t = open(f"compare_caseB${TAG:+_$TAG}_c{c}.txt").read().split("EBSD (NIST")[0]
    for label, _ in keys:
        rows.setdefault(label, []).append(float(re.search(re.escape(label) + r"\s+([\d.]+)", t).group(1)))
print(f"{'':46s}" + "".join(f"{c + ' um':>10s}" for c in cells) + f"{'EBSD':>10s}")
for label, k in keys:
    print(f"{label:46s}" + "".join(f"{v:10.2f}" for v in rows[label]) + f"{E[k]:10.2f}")
PY
echo "Saved in $PWD: ebsd_caseB.png, compare_*.txt, *_mrd.png"
