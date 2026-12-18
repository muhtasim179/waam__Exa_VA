#!/usr/bin/env bash
# Stage 1a -- does my build reproduce the developers' own example?
# Runs LLNL's directional-solidification example and compares the grains in two
# cross-sections with the reference files LLNL publishes in ExaCA-Data.
# Usage:  bash 1a_reference.sh          (reuses an earlier run if it finds one)
#         FORCE=1 bash 1a_reference.sh  (reruns ExaCA from scratch, ~10 min)
set -euo pipefail
source "$(dirname "$0")/common.sh"
check_binary
D=$VAL/01-reference; mkdir -p "$D"; cd "$D"
echo "### Stage 1a in $D"

# 1. reference data and the example input
[[ -d ExaCA-Data ]] || git clone -q https://github.com/LLNL/ExaCA-Data.git
[[ -f Inp_DirSolidification.json ]] || curl -sSfO \
  https://raw.githubusercontent.com/LLNL/ExaCA/master/examples/Inp_DirSolidification.json

# 2. the simulation: 200 x 200 x 200 cells of IN625, G = 5e5 K/m, cooling 3e5 K/s
#    The example file names its output TestProblemDirS.
cp Inp_DirSolidification.json Inp_TestProblemDirS.json
run_exaca TestProblemDirS

# 3. analysis -- the two cross-sections only. The 3D "RepresentativeVolume" in
#    LLNL's AnalyzeDirS.json computes per-grain bounding boxes on one thread and
#    can run for hours; it has no reference file to compare with anyway.
cat > AnalyzeDirS_cross.json <<'EOF'
{
    "Regions": {
        "XYCross": {"units": "cells", "zBounds": [198, 198],
                    "printPoleFigureData": true, "printInversePoleFigureData": true},
        "XZCross": {"units": "cells", "yBounds": [100, 100],
                    "printPoleFigureData": false, "printInversePoleFigureData": true}
    }
}
EOF
run_analysis AnalyzeDirS_cross.json TestProblemDirS

# 4. compare
echo
$PY reference \
  --mine-xy TestProblemDirS_XYCross_IPFCrossSectionData.txt \
  --ref-xy  ExaCA-Data/MTEX_Input/TestProblemDirS_XY198_IPFCrossSectionData.txt \
  --mine-xz TestProblemDirS_XZCross_IPFCrossSectionData.txt \
  --ref-xz  ExaCA-Data/MTEX_Input/TestProblemDirS_XZ100_IPFCrossSectionData.txt \
  | tee compare_reference.txt
echo
echo "Saved: $D/compare_reference.txt"
