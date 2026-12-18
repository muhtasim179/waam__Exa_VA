ExaCA validation kit
====================
Full instructions: the "ExaCA Model Validation - Step-by-Step Runbook" doc.

Put this folder at ~/exaca-validation/kit and run, in order:

  bash 0_check_env.sh          Stage 0  is the laptop ready?             10 s
  bash 1a_reference.sh         Stage 1a developers' example              ~2 min
  bash 1b_convergence.sh       Stage 1b time step + random-seed noise    ~7 min
  bash 1c_kinetics.sh          Stage 1c growth law vs IRF                ~2 min
  bash 2_cet_sweep.sh A        Stage 2  CET sweep, N0 = 1e15             ~5 min
  bash 2_cet_sweep.sh B        Stage 2  CET sweep, N0 = 1.25e14          ~5 min
  bash 2_cet_sweep.sh compare  Stage 2  table + cet_comparison.png
  bash 3a_caseB.sh             Stage 3a NIST Case B vs NIST's EBSD map   ~2 min + ~10 min (0.625 um)
  WIDTH=148 DEPTH=42 bash 3b_caseA.sh
                               Stage 3b NIST Case A, texture vs Kanak    ~3 min
  bash 4_figures.sh            thesis figures from your Stage 2-3 results ~1 min
                               -> ~/exaca-validation/figures/

Stage 3a needs NIST's example EBSD file, unzipped to
  ~/exaca-validation/03-ambench/nist/ebsd/shared EBSD data/High resolution Map Data 3.ctf

Each stage prints a VERDICT (or a table) and saves compare_*.txt in its folder.
FORCE=1 before any command reruns ExaCA instead of reusing earlier results.

Files
  common.sh         shared settings (paths, binary check); sourced by every script
  exaca_val.py      analysis: IRF inversion, comparisons, Hunt/Gaumann theory, EBSD
                    reading, ExaCA cross-section statistics, plots
  thermal_field.py  Stage 3: analytical laser-track temperature history (Rosenthal,
                    Eagar-Tsai), calibration to a measured pool, ExaCA file writer
                    python3 thermal_field.py selftest      checks the maths
  figures.py        the thesis figures (called by 4_figures.sh)
  IN625_props.json  IN625 properties, Gan et al. 2019 Table 1, taken at the solidus
  AMB2018-02_CaseB_boundary.csv
                    NIST's melt-pool boundary (their Figure 8) placed on the EBSD map's pixels
