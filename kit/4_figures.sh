#!/usr/bin/env bash
# Thesis figures for the ExaCA validation, made from your own Stage 3 results.
#   bash 4_figures.sh            -> ~/exaca-validation/figures/*.png  (about 1 min)
# Stage 2's figure is already made by 2_cet_sweep.sh compare (02-cet/cet_comparison.png);
# it is copied here too.
set -euo pipefail
source "$(dirname "$0")/common.sh"
F=$VAL/figures; mkdir -p "$F"
B=$VAL/03-ambench/caseB; A=$VAL/03-ambench/caseA
CTF=${CTF:-$VAL/03-ambench/nist/ebsd/shared EBSD data/High resolution Map Data 3.ctf}
FIG="python3 $KIT/figures.py"

echo "--- 1. EBSD vs ExaCA cross-sections (Stage 3a)"
CELL=${CELL:-1.25}
[[ -f $B/caseB_c$CELL.vtk ]] || { echo "STOP: run 3a_caseB.sh first ($B/caseB_c$CELL.vtk missing)"; exit 1; }
$FIG sections "$CTF" "$KIT/AMB2018-02_CaseB_boundary.csv" "$B/caseB_c$CELL.vtk" "$F/fig_3a_sections.png"

echo "--- 2. Stage 3a statistics summary"
$FIG metrics "$B/ebsd_caseB.json" "$B"/compare_caseB_c*.txt "$F/fig_3a_metrics.png"

echo "--- 3. Kanak et al. Fig. 3f reproduction (Stage 3b)"
VTK=$(ls "$A"/*.vtk 2>/dev/null | grep -v _Misorientations | head -1 || true)
[[ -n $VTK ]] || { echo "STOP: run 3b_caseA.sh first (no .vtk in $A)"; exit 1; }
$FIG kanak "$VTK" "$F/fig_3b_kanak.png"

echo "--- 4. Stage 2 CET figure"
cp "$VAL/02-cet/cet_comparison.png" "$F/fig_2_cet.png" 2>/dev/null && echo "  copied" \
  || echo "  (not found: run bash 2_cet_sweep.sh compare)"

echo "Figures in $F:"; ls -1 "$F"
