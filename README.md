# Standalone validation of ExaCA for laser-track solidification of IN625

Part of the B.Sc. thesis *Magnetohydrodynamic effects in wire arc additive manufacturing* (Department of Mechanical Engineering, BUET).
Author: Md. Muhtasim Fahim.

This repository validates the cellular automaton code [ExaCA](https://github.com/LLNL/ExaCA) on its own, before it is coupled to the thesis CFD model. Every thermal field used for comparison with theory or experiment is analytical or imposed, so no CFD error enters the comparison.

## Result in one table

| Stage | Test | Reference | Result |
| --- | --- | --- | --- |
| 1a | Reproduce the developers' directional-solidification example | ExaCA-Data reference output | pass (grain counts within counting noise) |
| 1b | Time-step convergence and seed noise | same run at half the time step | pass (0.1% change; seed spread about 27 times larger) |
| 1c | Steady tip undercooling against the growth law | IN625 interface response function | pass (within 1.7% at three speeds) |
| 2 | Columnar-to-equiaxed transition | Hunt (1984), Gäumann et al. (2001) | pass (within 9–13%; shift 1.93× vs 2.00×) |
| 3a | NIST AM-Bench AMB2018-02 Case B against the measured EBSD map | Stoudt et al. (2020) | grain size, rooting and texture pass; grain shape fails (explained by the θ_min criterion of Rolchigo et al., 2025) |
| 3b | NIST Case A against Kanak et al. (2025), Fig. 3f | published model result | reproduced (peak 2.19 at 43.8° vs 2.40 at 42.5°; 2.57 with alternative settings) |

The full write-up is in [`docs/thesis_chapter_exaca_validation.md`](docs/thesis_chapter_exaca_validation.md).

## Layout

| Folder | Contents |
| --- | --- |
| `kit/` | All scripts: one shell script per stage, plus `exaca_val.py` (analysis), `thermal_field.py` (Eagar–Tsai heat source) and `figures.py` |
| `01-reference/` | Stage 1a and 1b results |
| `01-kinetics/` | Stage 1c results |
| `02-cet/` | Stage 2 results |
| `03-ambench/` | Stage 3a (Case B) and 3b (Case A) results |
| `figures/` | Figures made by `kit/4_figures.sh` |
| `docs/` | Thesis chapter draft, step-by-step runbook, and a plain-language explanation |

Each stage folder keeps its `compare_*.txt` summaries, logs, small input files and plots. Large outputs (`.vtk`, `.catemp`) are not stored; the scripts regenerate them.

## Requirements

- ExaCA 2.2.0-dev, commit `143c9b6`, built with Kokkos (OpenMP back end) in **Release** mode (`-DCMAKE_BUILD_TYPE=Release`; without it ExaCA runs about 7 times slower).
- Python 3 with NumPy, SciPy and Matplotlib.
- Tested on Ubuntu under WSL2 on a laptop.

## Running

```bash
cd kit
bash 0_check_env.sh        # checks ExaCA and Python
bash 1a_reference.sh       # 1a: developers' example
bash 1b_convergence.sh     # 1b: time step and seeds
bash 1c_kinetics.sh        # 1c: growth kinetics
bash 2_cet_sweep.sh A      # 2: CET, N0 = 1e15 m^-3
bash 2_cet_sweep.sh B      # 2: CET, N0 = 1.25e14 m^-3
bash 3a_caseB.sh           # 3a: NIST Case B vs EBSD (needs the NIST EBSD map, see below)
WIDTH=148 DEPTH=42 bash 3b_caseA.sh   # 3b: NIST Case A vs Kanak et al.
bash 4_figures.sh          # figures
```

Sensitivity run with the settings in Kanak et al.'s repository:

```bash
RUN_NAME=caseA_repo DENSITY=50 DTN=1 GRAIN=20 CELL=2.5 WIDTH=148 DEPTH=42 bash 3b_caseA.sh
```

## Data not included

- **NIST AM-Bench AMB2018-02 EBSD map** (Case B, `High resolution Map Data 3.ctf`): download from the NIST AM-Bench data portal and place it under `03-ambench/nist/ebsd/`. The melt-pool boundary `kit/AMB2018-02_CaseB_boundary.csv` was traced from NIST's published figure and registered onto the map's pixels.
- **ExaCA-Data reference output** for Stage 1a: from the ExaCA developers' ExaCA-Data repository.
- **ExaCA source**: use the official repository at the commit above.

## Main references

- Rolchigo, M., et al. (2022). ExaCA: a performance portable exascale cellular automata application for alloy solidification modeling. *Computational Materials Science* 214, 111692.
- Knapp, G.L., et al. (2023). Calibrating uncertain parameters in melt pool simulations of additive manufacturing. *Computational Materials Science* 218, 111904.
- Kanak, R.I., Sanjana, T.H., Sarker, A., Saha, S. (2025). Process–microstructure coupling in reduced gravity laser welding via open-source multiphysics simulation framework. arXiv:2511.15725.
- Lane, B., et al. (2020); Stoudt, M.R., et al. (2020). AM-Bench AMB2018-02 measurements, *Integrating Materials and Manufacturing Innovation* 9.
- Rolchigo, M., et al. (2025). On the numerical sensitivity of cellular automata grain structure predictions to large thermal gradients and cooling rates. *Computational Materials Science* 249, 113648.

The full list is in the thesis chapter.
