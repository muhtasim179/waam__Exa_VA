#!/usr/bin/env bash
# Time step convergence check for ExaCA.
# Runs the same resampled slab twice -- once at the baseline time step, once at
# half -- and compares the grain statistics. Everything else is held identical,
# including RandomSeed, so any difference is the time step alone.
#
# Usage:  bash run_timestep_convergence.sh
set -euo pipefail

# ---------------------------------------------------------------- settings
EXACA=$HOME/exaca-install/bin/ExaCA
ANALYSIS=$HOME/exaca-install/bin/ExaCA-GrainAnalysis
RESAMPLER=$HOME/exaca-runs/resample_exaca.py          # adjust if elsewhere
SOURCE_CSV=$HOME/exaca-runs/exaca_E1_slab_x14-16mm.csv # adjust if elsewhere

WORK=$HOME/exaca-validation/01-reference/convergence
CELL=25            # micron
DT_BASE=2          # microseconds
DT_HALF=1

mkdir -p "$WORK" && cd "$WORK"

# ---------------------------------------------------------------- 1. data
if [[ ! -f slab_${CELL}um.catemp ]]; then
  echo "### Generating the ${CELL} um temperature file"
  python3 "$RESAMPLER" "$SOURCE_CSV" --cell-size $CELL --time-step $DT_BASE \
          -o slab_${CELL}um.catemp
else
  echo "### Reusing existing slab_${CELL}um.catemp"
fi

# ---------------------------------------------------------------- 2. inputs
# Written here rather than edited by hand so the two runs are provably
# identical apart from TimeStep and OutputFile.
write_input () {   # $1 = time step (us), $2 = output basename
cat > Inp_${2}.json <<EOF
{
   "SimulationType": "FromFile",
   "MaterialFileName": "Al5Mg.json",
   "GrainOrientationFile": "GrainOrientationVectors.csv",
   "RandomSeed": 0,
   "Domain": {
       "CellSize": ${CELL},
       "TimeStep": $1,
       "NumberOfLayers": 1,
       "LayerOffset": 0
   },
   "Nucleation": {
      "Density": 0.0156,
      "MeanUndercooling": 5,
      "StDev": 0.5
   },
   "TemperatureData": {
       "LayerwiseTempRead": false,
       "TemperatureFiles": ["slab_${CELL}um.catemp"]
   },
   "Substrate": {
      "MeanBaseplateGrainSize": ${CELL},
      "BaseplateTopZ": 0.0
   },
   "Printing": {
      "PathToOutput": "./",
      "OutputFile": "$2",
      "PrintBinary": false,
      "PrintExaConstitSize": 0,
      "Interlayer": {
          "Fields": ["GrainID", "LayerID", "GrainMisorientation"]
      }
   }
}
EOF
python3 -m json.tool Inp_${2}.json > /dev/null
}

write_input $DT_BASE dt${DT_BASE}us
write_input $DT_HALF dt${DT_HALF}us

# Region: entirely inside the fully melted part of the slab.
# The domain is 80 x 80 x 120 cells. Coarse z levels -0.75, -0.25 and +0.25 mm
# were melted in all 16 of their cells, and they occupy fine z indices 20-79.
# A margin is left on every side. Only cheap statistics are requested --
# BuildTransAspectRatio and Extent need per-grain bounding boxes and are
# single-threaded, which makes them extremely slow on a region this size.
cat > AnalyzeSlab.json <<'EOF'
{
    "Regions": {
        "MeltedVolume": {
            "units": "cells",
            "xBounds": [4, 75],
            "yBounds": [4, 75],
            "zBounds": [22, 77],
            "printExaConstit": false,
            "printAvgStats": ["GrainTypeFractions", "Misorientation", "Size"]
        },
        "XZCross": {
            "units": "cells",
            "yBounds": [40, 40],
            "printInversePoleFigureData": true
        }
    }
}
EOF
python3 -m json.tool AnalyzeSlab.json > /dev/null

# ---------------------------------------------------------------- 3. run
for DT in $DT_BASE $DT_HALF; do
  NAME=dt${DT}us
  echo
  echo "###############################################################"
  echo "### TimeStep = ${DT} us"
  echo "###############################################################"
  /usr/bin/time -v "$EXACA" Inp_${NAME}.json 2>&1 | tee log_${NAME}.txt \
    | grep -E "Domain size|time step is|cooled below solidus|Time for final layer|fraction of the solidified"
  echo "--- analysis"
  "$ANALYSIS" AnalyzeSlab.json ${NAME} 2>&1 | tee log_analysis_${NAME}.txt \
    | grep -E "did not undergo melting|volume fraction|misorientation|grains in this volume"
done

# ---------------------------------------------------------------- 4. compare
echo
echo "###############################################################"
echo "### CONVERGENCE COMPARISON"
echo "###############################################################"
python3 - "$DT_BASE" "$DT_HALF" <<'PY'
import re, sys, numpy as np
from collections import Counter

base, half = sys.argv[1], sys.argv[2]

def avg_stats(dt):
    t = open(f"log_analysis_dt{dt}us.txt").read()
    g = lambda p: (float(re.search(p, t).group(1)) if re.search(p, t) else float("nan"))
    return {
        "grains":          g(r"There are (\d+) grains"),
        "mean volume um3": g(r"mean grain volume is ([\d.]+)"),
        "nucleated frac":  g(r"volume fraction of the region consisting of nucleated grains is ([\d.]+)"),
        "misor. to Z deg": g(r"relative to the Z direction \(in degrees\): ([\d.]+)"),
    }

def slice_stats(dt):
    d = np.loadtxt(f"dt{dt}us_XZCross_IPFCrossSectionData.txt")
    keys = [tuple(r) for r in np.round(d[:, :3], 4)]
    a = np.array(sorted(Counter(keys).values(), reverse=True))
    return {"slice cells": float(d.shape[0]),
            "slice grains": float(len(a)),
            "slice mean area": float(a.mean()),
            "slice median area": float(np.median(a))}

def runtime(dt):
    t = open(f"log_dt{dt}us.txt").read()
    m = re.search(r"Time for final layer was ([\d.]+)", t)
    return {"CA time s": float(m.group(1)) if m else float("nan")}

A, B = {}, {}
for d, tgt in ((base, A), (half, B)):
    tgt.update(avg_stats(d)); tgt.update(slice_stats(d)); tgt.update(runtime(d))

print(f"{'quantity':22s} {'dt='+base+'us':>14s} {'dt='+half+'us':>14s} {'change':>10s}")
print("-" * 64)
worst, worst_q = 0.0, ""
for k in A:
    a, b = A[k], B[k]
    pct = 100 * (b - a) / a if a not in (0, float("nan")) else float("nan")
    print(f"{k:22s} {a:14.4g} {b:14.4g} {pct:9.1f}%")
    if k not in ("CA time s", "slice cells") and abs(pct) > worst:
        worst, worst_q = abs(pct), k
print("-" * 64)
print(f"Largest change in a physical quantity: {worst:.1f}%  ({worst_q})")
print()
print("  < 5%   -> converged. Quote the baseline time step and this table.")
print("  5-15%  -> marginal. Halve again and see whether it settles.")
print("  > 15%  -> not converged. Use the smaller step for production runs.")
PY
