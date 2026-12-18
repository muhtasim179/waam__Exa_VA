# Shared settings for every validation script. Sourced, not run.
# Override any of these on the command line, e.g.  VAL=~/other bash 2_cet_sweep.sh A

EXACA_PREFIX=${EXACA_PREFIX:-$HOME/exaca-install}     # the fast OpenMP build
EXACA=$EXACA_PREFIX/bin/ExaCA
GA=$EXACA_PREFIX/bin/ExaCA-GrainAnalysis
VAL=${VAL:-$HOME/exaca-validation}                    # all validation work lives here
KIT=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)     # folder holding these scripts
PY="python3 $KIT/exaca_val.py"
export EXACA_PREFIX
export OMP_PROC_BIND=${OMP_PROC_BIND:-spread} OMP_PLACES=${OMP_PLACES:-threads}

# Refuse to run with the slow serial build or a stale binary.
check_binary () {
  local hdr
  hdr=$("$EXACA" 2>&1 | head -20) || true
  if ! grep -q "KOKKOS_ENABLE_OPENMP: yes" <<<"$hdr"; then
    echo "STOP: $EXACA is not the OpenMP build. Run 0_check_env.sh." >&2; exit 1
  fi
}

# run_exaca NAME : runs Inp_NAME.json, logs to log_NAME.txt, prints wall time.
# Skips the run if NAME.vtk already exists, unless FORCE=1.
run_exaca () {
  local n=$1
  if [[ -f $n.vtk && ${FORCE:-0} != 1 ]]; then
    echo "  [$n] result exists, reusing it (FORCE=1 to rerun)"; return 0
  fi
  python3 -m json.tool "Inp_$n.json" > /dev/null || { echo "bad JSON in Inp_$n.json" >&2; exit 1; }
  local t0=$SECONDS
  if ! "$EXACA" "Inp_$n.json" > "log_$n.txt" 2>&1; then
    echo "  [$n] ExaCA FAILED -- last lines of log_$n.txt:" >&2; tail -5 "log_$n.txt" >&2; exit 1
  fi
  echo "  [$n] done in $(( SECONDS - t0 )) s"
}

# run_analysis ANALYSIS_JSON NAME : writes log_analysis_NAME.txt
run_analysis () {
  "$GA" "$1" "$2" > "log_analysis_$2.txt" 2>&1 \
    || { echo "  [$2] analysis FAILED, see log_analysis_$2.txt" >&2; exit 1; }
}
