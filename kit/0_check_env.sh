#!/usr/bin/env bash
# Stage 0 -- check the laptop is ready. Changes nothing; only looks.
# Usage:  bash 0_check_env.sh
source "$(dirname "$0")/common.sh"
ok=0; bad=0
pass () { echo "  OK    $*"; ok=$((ok+1)); }
fail () { echo "  FIX   $*"; bad=$((bad+1)); }

echo "== 1. Which ExaCA runs when you type 'ExaCA'"
mapfile -t all < <(type -ap ExaCA 2>/dev/null)
if [[ ${#all[@]} -eq 0 ]]; then fail "'ExaCA' not on PATH (scripts still work; they call $EXACA directly)"
else
  echo "        found: ${all[*]}"
  [[ ${all[0]} == "$EXACA" ]] && pass "first on PATH is $EXACA" \
    || fail "first on PATH is ${all[0]} -- add  export PATH=$EXACA_PREFIX/bin:\$PATH  to ~/.bashrc"
fi

echo "== 2. The build itself"
if [[ -x $EXACA ]]; then
  hdr=$("$EXACA" 2>&1 | head -20)
  commit=$(grep -oP "commit:\s+\K\w+" <<<"$hdr" || true)
  grep -q "KOKKOS_ENABLE_OPENMP: yes" <<<"$hdr" && pass "OpenMP build" || fail "NOT OpenMP -- wrong binary"
  [[ $commit == 143c9b6* ]] && pass "commit $commit (the one every earlier result used)" \
    || fail "commit is $commit, expected 143c9b6... -- results will not match earlier runs"
  threads=$(grep -oP "thread_pool_topology\[ \d+ x \K\d+" <<<"$hdr" || echo "?")
  echo "        threads: $threads"
else fail "$EXACA not found"; fi
[[ -x $GA ]] && pass "ExaCA-GrainAnalysis present" || fail "ExaCA-GrainAnalysis missing"
[[ -d $HOME/ExaCA-install ]] && fail "slow serial build still at ~/ExaCA-install -- rename it"

echo "== 3. Data files ExaCA needs (in $EXACA_PREFIX/share/ExaCA)"
for f in Inconel625.json GrainOrientationVectors.csv GrainOrientationEulerAnglesBungeZXZ.csv \
         GrainOrientationRGB_IPF-Z.csv; do
  [[ -f $EXACA_PREFIX/share/ExaCA/$f ]] && pass "$f" || fail "$f missing"
done
[[ -f $EXACA_PREFIX/share/ExaCA/Al5Mg.json ]] && pass "Al5Mg.json (needed only for Stage 1b)" \
  || echo "  note  Al5Mg.json absent -- only Stage 1b uses it"

echo "== 4. Python"
python3 - <<'PY' && pass "numpy, scipy, matplotlib" || fail "pip install --user numpy scipy matplotlib"
import numpy, scipy, matplotlib
PY

echo "== 5. Machine"
echo "        cores $(nproc), RAM $(free -g | awk '/Mem:/{print $2}') GB, free disk $(df -h "$HOME" | awk 'NR==2{print $4}')"

echo "== 6. Earlier validation work found in $VAL"
for p in 01-reference/TestProblemDirS.vtk \
         01-reference/convergence/log_analysis_dt2us.txt \
         01-reference/convergence/log_analysis_dt1us.txt \
         01-reference/convergence/log_analysis_seed1.txt \
         01-reference/ExaCA-Data/MTEX_Input; do
  [[ -e $VAL/$p ]] && echo "        have  $p" || echo "        --    $p"
done

echo
echo "Summary: $ok OK, $bad to fix."
[[ $bad -eq 0 ]] && echo "Ready. Next: bash 1a_reference.sh"
