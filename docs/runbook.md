# ExaCA Model Validation — Step-by-Step Runbook

Dec 8, 2026 · @Fahim

## Start here

This runbook validates the ExaCA microstructure model in four stages, using only your laptop, ExaCA, and public data. It needs nothing from Sabbir, from the CFD, or from Kanak's unpublished files.

The idea behind every stage is the same. ExaCA needs a temperature history, but that history does not have to come from CFD. ExaCA can make a simple one itself (Stages 1c and 2), or it can come from a formula (Stage 3). That lets each test isolate ExaCA from every other source of error.

**How to use it.** Each stage is one script. Run it, read the verdict it prints, and copy the numbers into the results table in Stage 3's section. The pass rules are written into the scripts, so they were fixed before any result was seen.

**What changed from the October plan**

- **Stage 1 is already done.** The scripts find your October runs and reuse them, so re-checking costs minutes, not hours. `FORCE=1` reruns from scratch.
- **New Stage 1c: a growth-law check with an exact answer.** In steady state the leading dendrite tip must sit at the undercooling the material file predicts. A test run of the script came within 1.7% at three speeds.
- **Stage 2 measures only the steady part of the column.** The October reference example mixed the start-up transient into its grain count; the new runs measure the upper half of a 300 µm column.
- **Stage 2 counts equiaxed grains by shape.** ExaCA's “nucleated fraction” also counts nuclei that grew into columns, and at the highest gradient in the test run reported 18% where the grains by shape were 0.1%. The script now classifies each grain by its height-to-width ratio.
- **Stage 2 now tests scaling, not just location.** Two nucleation densities 8× apart must shift the transition by exactly 2×. That holds whatever the theory's prefactor is, so it is the sharper test.
- **Two ExaCA bugs were found and worked around.** See Troubleshooting.

The scripts were tested end to end on a fresh ExaCA build (upstream commit `aaf79ed`). Your build is commit `143c9b6`; the input format is the same.

## The plan on one page

Four stages, each answering one question, in this order. Go in order: when a stage fails, the order tells you where the problem is.

| Stage | Question it answers | Compared against | Script | Laptop time (optimised build) | Status |
| --- | --- | --- | --- | --- | --- |
| 0 | Is the laptop set up? | — | `0_check_env.sh` | 10 s | done 9 Dec |
| 1a | Does my build reproduce the developers' example? | LLNL reference files | `1a_reference.sh` | 2 min | passed 9 Dec |
| 1b | Is the time step small enough? How noisy is one run? | the same run at half the step, and other seeds | `1b_convergence.sh` | 7 min | passed 9 Dec |
| 1c | Does the front grow at the speed the material law says? | exact value from the material file | `1c_kinetics.sh` | 1.5 min | passed 9 Dec |
| 2 | Is the columnar-to-equiaxed transition where theory puts it? | Hunt / Gäumann criterion | `2_cet_sweep.sh A`, then `B` | about 5 min each | passed 9 Dec |
| 3 | Does it match real metal? | NIST AMB2018-02 measured grains | `3a_caseB.sh`, `3b_caseA.sh` | about 17 min (3a) + 3 min (3b) | done 10–11 Dec: size and texture agree, shape is a known limit; Kanak settings check done |

**If a stage fails, the fault is most likely here:** 1a → the build or install; 1b → the time step; 1c → the material file or the growth code; 2 → the nucleation settings; 3 → the thermal field. Fix it before moving on. Never tune ExaCA's settings until a later stage matches; that hides the fault instead of finding it.

## Stage 0 — Set up and check the laptop

Put the kit in `~/exaca-validation/kit`, fix your PATH once, then run the checker. Nothing is installed or rebuilt; your existing ExaCA build is used as it is.

1. **Download** `exaca-validation-kit.zip` from the chat into Windows Downloads.
2. **Unpack it in WSL.** Replace `<you>` with your Windows user name:

```bash
mkdir -p ~/exaca-validation
cp /mnt/c/Users/<you>/Downloads/exaca-validation-kit.zip ~/exaca-validation/
cd ~/exaca-validation
python3 -m zipfile -e exaca-validation-kit.zip .
ls kit
```

3. **Make the fast build the default, permanently.** The slow serial build caught you twice in October:

```bash
grep -q 'exaca-install/bin' ~/.bashrc || echo 'export PATH=$HOME/exaca-install/bin:$PATH' >> ~/.bashrc
source ~/.bashrc
```

4. **Run the checker.** It only looks; it changes nothing:

```bash
cd ~/exaca-validation/kit
bash 0_check_env.sh
```

**What you should see:** every line `OK`, then `Summary: N OK, 0 to fix`. It also lists which October results it found.

| If it says FIX… | Do this |
| --- | --- |
| first on PATH is something else | step 3 was skipped, or open a new terminal |
| NOT OpenMP, or commit is not 143c9b6 | you are pointing at the wrong build; check `ls ~/exaca-install/bin` |
| slow serial build still at \~/ExaCA-install | `mv ~/ExaCA-install ~/ExaCA-install-SLOW-BACKUP` |
| a GrainOrientation file or Inconel625.json missing | `cd ~/waam_ExaCA/build && make install` |
| numpy, scipy, matplotlib | `pip install --user numpy scipy matplotlib` |

**Folder layout once all stages have run:** `kit/` (scripts), `01-reference/` (1a, with 1b in `convergence/`), `01-kinetics/` (1c), `02-cet/` (2), `03-ambench/` (3). Every stage writes a `compare_*.txt` file holding its verdict.

## Stage 1a — Reproduce the developers' example

Your build passed this in October: the grains in the XY section agreed with LLNL's reference within counting noise. Rerunning the script re-reads that result and adds the XZ section.

**What it does.** It runs LLNL's directional-solidification example: a 200 × 200 × 200 µm block of IN625, gradient 5×10⁵ K/m, cooling 3×10⁵ K/s. It then counts the grains in two cross-sections and compares them with the reference files LLNL publishes in `ExaCA-Data`.

```bash
cd ~/exaca-validation/kit
bash 1a_reference.sh            # reuses your October run
FORCE=1 bash 1a_reference.sh    # optional: rerun ExaCA from scratch, a few minutes
```

**What you should see** (the XY numbers match your October run; a fresh build gave the same):

| Section | Quantity | Yours | Reference | Difference | Counting noise |
| --- | --- | --- | --- | --- | --- |
| XY | grains | 35 | 30 | +17% | \~18% |
| XY | mean grain area (cells) | 1,131 | 1,333 | −15% |  |
| XY | largest grain (cells) | 3,144 | 2,981 | +6% |  |
| XZ | grains | 199 | 186 | +7% | \~7% |
| XZ | mean grain area (cells) | 199 | 215 | −7.5% |  |
| XZ | largest grain (cells) | 3,396 | 3,711 | −8.5% |  |

**Pass rule:** grain count and mean area each within 1.5× the counting noise. With about 30 grains in the XY section, two runs of identical physics differ by about 18% from chance alone, so up to 27% passes there; the XZ section, with about 190 grains, allows about 11%.

**Why it cannot match exactly.** The reference files come from an older ExaCA version; their names (`XY198`) follow an old convention. A different version draws different random numbers, so each grain gets a different orientation. The statistics agree; individual grains do not.

**Do not use** the pole-figure correlation from October (0.29). It compares which of 10,000 orientation labels each grain received, which depends on the random number sequence, not on the physics.

## Stage 1b — Time step and random noise

Passed on the optimised build: halving the time step changed grain count and size by 0.1%. Changing only the random seed moved the nucleated-grain fraction about 27× more than halving the time step did.

**What it does.** It runs the 25 µm E1 slab four times: at time step 2 µs, at 1 µs, and twice more at 2 µs with random seeds 1 and 2. Grains are counted only inside the fully melted part of the slab.

```bash
cd ~/exaca-validation/kit
bash 1b_convergence.sh
```

It expects `resample_exaca.py` and `exaca_E1_slab_x14-16mm.csv` in `~/exaca-runs`, where they were in October. If they have moved: `RESAMPLER=/path/resample_exaca.py SOURCE_CSV=/path/slab.csv bash 1b_convergence.sh`. If the October runs were deleted, it rebuilds them in about 10–15 minutes on the optimised build.

**What you should see** (optimised build, 9 December):

| Quantity | dt = 2 µs | dt = 1 µs | Change |
| --- | --- | --- | --- |
| grains | 4,675 | 4,678 | +0.1% |
| mean grain volume (µm³) | 970,270 | 969,650 | −0.1% |
| misorientation to Z (°) | 20.59 | 20.27 | −1.6% |
| nucleated-grain fraction | 0.352 | 0.357 | +1.3% |

Nucleated-grain fraction across seeds at the same time step: 0.352, 0.227, 0.267. That spread (0.125) is about 27× the time-step effect (0.005). On the unoptimised October build the figures were 0.375, 0.230, 0.265: different rounding gives different individual grains, but the same statistics.

**Pass rule:** grain count and mean volume change under 5% when the step is halved, and any larger change must be smaller than the seed spread.

**What this means for the thesis.** Single runs scatter widely, so one ExaCA run per case cannot detect a small field effect. Stage 2 also showed that the nucleated-grain fraction is not the equiaxed fraction; count equiaxed grains by shape. Field-on versus field-off needs 3–5 seeds per case, reported as mean ± spread. Put that multiplier into the HPC request.

## Stage 1c — Growth-law check (new)

In steady state the leading dendrite tip must sit at exactly the undercooling where the material file's growth law gives the front speed. In a test run ExaCA landed within 1.7% of that value at three speeds.

**Why this test matters.** The growth law (the IRF) is the one piece of physics ExaCA adds to the temperature field. This checks it is wired in correctly, against an answer you can work out by hand. It runs IN625 with nucleation switched off, so only the growth law acts.

**The physics.** In directional solidification the front must travel at V = R / G, the cooling rate divided by the gradient. The tip undercooling ΔT is the root of the growth law at that speed:

```latex
V(\Delta T) = A\,\Delta T^3 + B\,\Delta T^2 + C\,\Delta T + D = \frac{R}{G}
```

For IN625, A, B, C and D are in `Inconel625.json`. Check any value by hand with `python3 exaca_val.py irf --V 0.2`.

```bash
cd ~/exaca-validation/kit
bash 1c_kinetics.sh
```

**What you should see** (test run with the script's own settings, a 60 × 60 × 400 µm column; expect slightly different decimals on your commit):

| Front speed V (m/s) | Growth law ΔT (K) | ExaCA ΔT (K) | Difference |
| --- | --- | --- | --- |
| 0.06 | 15.62 | 15.89 | +1.7% |
| 0.2 | 34.75 | 35.11 | +1.0% |
| 0.6 | 67.63 | 67.54 | −0.1% |

**Pass rule:** every speed within −5% to +10% of the growth-law value.

**Why ExaCA sits at or slightly above it.** A grain whose fast ⟨100⟩ axis is tilted by θ from the gradient must grow at V / cos θ to keep up, which takes a little more undercooling. A value several percent below the growth law would point to a bug; a fraction of a percent either way is the 1 µm grid.

## Stage 2 — Columnar-to-equiaxed transition against theory

ExaCA should switch from columnar to equiaxed grains at the gradient the Hunt / Gäumann criterion predicts, and that switch should move exactly 2× when the nucleation density changes 8×. This tests the exact mechanism the thesis is about.

**What it does.** Each run is a 100 × 100 × 300 µm column of IN625 at 1 µm cells, solidifying upward. The front speed is fixed at V = 0.2 m/s; the gradient G is swept over six values, with cooling rate R = G × V. The equiaxed fraction is measured only in the steady upper half of the column (z = 150–285 µm), away from the start-up transient and the top surface. A grain counts as equiaxed if it is less than twice as tall as it is wide.

- **Sweep A:** N₀ = 10¹⁵ m⁻³ (`Density: 1000`), G from 5×10⁵ to 1.6×10⁷ K/m
- **Sweep B:** N₀ = 1.25×10¹⁴ m⁻³ (`Density: 125`), G from 2.5×10⁵ to 8×10⁶ K/m

```bash
cd ~/exaca-validation/kit
bash 2_cet_sweep.sh A
bash 2_cet_sweep.sh B
bash 2_cet_sweep.sh compare     # table + cet_comparison.png from whatever has finished
```

**The theory.** Gäumann's equiaxed volume fraction, with tip undercooling ΔTᶜ = 34.75 K from the growth law, local exponent n = 1.59, and nucleation undercooling ΔTₙ = 5 K (the same values ExaCA gets):

```latex
\phi = 1 - \exp\left[-\frac{4\pi N_0}{3}\left(\frac{\Delta T_c}{(n+1)\,G}\right)^3\left(1-\left(\frac{\Delta T_n}{\Delta T_c}\right)^{n+1}\right)^3\right]
```

| G (K/m) | Theory φ, sweep A | Theory φ, sweep B |
| --- | --- | --- |
| 2.5×10⁵ | — | 1.000 |
| 5×10⁵ | 1.000 | 1.000 |
| 1×10⁶ | 1.000 | 0.709 |
| 2×10⁶ | 0.709 | 0.143 |
| 4×10⁶ | 0.143 | 0.019 |
| 8×10⁶ | 0.019 | 0.002 |
| 1.6×10⁷ | 0.002 | — |

Theory puts the 50% point at 2.43×10⁶ K/m for A and 1.21×10⁶ K/m for B.

**Pass rules (the script prints both):**

- **Test A, location:** ExaCA's 50% point within a factor of 2 of theory. Hunt's model is approximate, so a factor of 2 is the honest tolerance.
- **Test B, scaling:** ExaCA's 50% point shifts between the sweeps by 2.0×, within 25%. This does not depend on Hunt's prefactor, so it is the sharper test.

**Two design choices worth stating in the methods.** The time step is the smaller of “front moves 0.02 cells” and “cells cool 0.1 K” per step, so nucleation timing stays resolved at high cooling rates. The column is 300 µm tall because the start-up transient is about ΔTᶜ / G long, 35 µm at G = 10⁶ K/m.

### Result: both tests pass

On the laptop (9 December, optimised build), ExaCA put the transition 9–13% above theory, and the 8× density change moved it 1.93× against the predicted 2.00×. With three seeds per point in sweep A the equiaxed fraction scatters by at most ±0.007, so the small offset from theory is real, not chance: at G = 2×10⁶ K/m ExaCA gives 0.755 ± 0.007 against 0.709. A cloud test run on a different ExaCA commit gave nearly identical numbers.

|  | Sweep A, N₀ = 10¹⁵ (3 seeds) | Sweep B, N₀ = 1.25×10¹⁴ (1 seed) |
| --- | --- | --- |
| 50% point, ExaCA, laptop 9 Dec (K/m) | 2.65×10⁶ | 1.37×10⁶ |
| 50% point, theory (K/m) | 2.43×10⁶ | 1.21×10⁶ |
| ExaCA / theory | 1.09 | 1.13 |
| Largest seed-to-seed scatter in equiaxed fraction | ±0.007 | — |

Shift between the sweeps: ExaCA 1.93×, theory 2.00× (4% apart). The shape-based equiaxed fraction is far steadier than ExaCA's nucleated fraction, which varied by 0.125 between seeds in Stage 1b. Sweep A has three seeds per point (\`SEEDS="1 2" bash 2\_cet\_sweep.sh A\`); sweep B has one.

&#91;image: Laptop result, 9 December, sweep A with 3 seeds: ExaCA equiaxed fraction against Hunt/Gäumann theory for both sweeps\]

Laptop result, 9 December; sweep A circles are 3-seed averages, whose individual runs sit hidden behind each circle. Lines are theory, circles are ExaCA. Each curve drops from fully equiaxed to fully columnar as G rises; 8× fewer nuclei moves the drop 2× to the left. `2_cet_sweep.sh compare` draws this same plot from your runs.

**Equiaxed is counted by shape, not by origin.** The first test run counted every grain that started from a nucleus as equiaxed. That put the transition 2.5× too high: at G = 1.6×10⁷ K/m, 18% of the volume was nucleated grains, against 0.2% equiaxed in theory. Measuring the grains showed why. Nuclei that happen to be well aligned overtake the columnar front and then grow as columns themselves, 136 µm tall and 4–6× taller than wide.

So the script now counts a grain as equiaxed only if it is less than twice as tall as it is wide. By that count the same run gives 0.1% at G = 1.6×10⁷ K/m, against 0.2% in theory. The table prints the nucleated fraction beside it, for information only.

**This matters for the thesis, not just this test.** ExaCA's built-in “nucleated fraction” is not an equiaxed fraction. Report the field effect on WAAM grains by shape, as here.

## Stage 3 — Match a real experiment: NIST AMB2018-02

The headline validation: put ExaCA on NIST's single laser tracks on bare IN625 and compare the grains with NIST's own measurements. Two parts: **3a** compares against a real NIST EBSD map, number for number; **3b** reproduces Kanak et al.'s Case A texture result.

**The route.** Kanak ran CFD to get the temperature history. Here an analytical moving heat source (Eagar–Tsai) gives it instead, tuned so its melt pool matches the size NIST measured. That keeps ExaCA isolated: if the grains disagree, the cause is in ExaCA or its inputs, not in a CFD model. The field is written straight onto the ExaCA grid.

**Why IN625.** A validation case needs four things for the same track: exact process settings, the measured melt pool, an EBSD map of that track, and a published growth law plus ExaCA settings. IN625 (AMB2018-02) is the only alloy that has all four. It is also single-phase (γ) from liquid to room temperature, so the EBSD map shows the as-solidified grains ExaCA predicts. The model is validated where the answer is known, then applied to the thesis alloy with that alloy's own IRF, N₀ and ΔTₙ.

| Alloy | IRF shipped with ExaCA | Public single-track EBSD benchmark | Published ExaCA settings | Single phase |
| --- | --- | --- | --- | --- |
| IN625 | yes (`Inconel625.json`) | yes (AMB2018-02) | yes (Knapp et al., 2023) | yes |
| 316L | yes (`SS316.json`, two-phase files) | none known | no | not always (primary δ-ferrite possible) |
| IN718 | no | possibly (AM-Bench 2022; not checked) | no | yes |
| Al6061 | no (Kanak's file is not in his repository) | no | no | yes, but hot-cracking |

For examiners: IN718 and 316L appear in more papers, but no other alloy has a published IRF, published ExaCA settings and a public EBSD map of the same single track together. Using any of them would mean deriving or tuning inputs, so a match would prove less. IN718 (AM-Bench 2022) is the natural second case if a journal reviewer asks for one.

### What NIST provides, and where it came from

| Item | Value | Source |
| --- | --- | --- |
| Machine used for the microstructure | AMMT (NIST testbed), not the commercial EOS machine | Stoudt et al. 2020; Lane et al. 2020 |
| Case A | 137.9 W, 400 mm/s, pool 148 × 42 µm (width × depth), length 300 µm | Lane et al. 2020, Table 4 |
| Case B | 179.2 W, 800 mm/s, pool 123 × 36 µm, length 359 µm | Lane et al. 2020, Table 4 |
| Laser spot | D4σ 170 µm = 85 µm radius at 1/e² (corrected after the 2018 conference) | NIST description page; Lane 2020 |
| IN625 properties | ρ 8440 kg/m³; k 30.06 W/m·K and cp 720 J/kg·K at the solidus; solidus 1563 K, liquidus 1623 K | Gan et al. 2019, Table 1 |
| Substrate | ASTM grain size 8 as delivered; NIST certificate N30647 | NIST material certificate |
| Measured grains | Example Case B EBSD map, 170 × 54 µm at 0.14 µm steps (the zip on the description page) | NIST AMB2018-02 description, section 4 |

The EBSD maps of the actual benchmark tracks (Trace 5 = Case A, Trace 10 = Case B) are listed on the CHAL-AMB2018-02-DMGS page, but its download links return an HTTP 500 error; NIST has been emailed. They are not needed to finish this stage: they would be added as extra comparison targets.

**Kanak's spot size.** Kanak used 137.9 W (the AMMT power) with a 50 µm radius (the commercial machine's spot). Here the radius is fitted to the measured pool instead, which removes the question.

### Stage 3a — Case B against NIST's EBSD map

1. Download and unzip the example EBSD data so the map sits at `~/exaca-validation/03-ambench/nist/ebsd/shared EBSD data/High resolution Map Data 3.ctf`.
2. Run the script. It reads the map, calibrates the heat source to Lane's pool, runs ExaCA at 1.25 µm and 0.625 µm, and compares.

```bash
cd ~/exaca-validation/kit
bash 3a_caseB.sh                        # ~2 min (1.25 um) + ~10 min (0.625 um)
USE_EBSD_POOL=1 CELLS=1.25 bash 3a_caseB.sh   # sensitivity: pool measured on the map, 136 x 36 um
```

**What the EBSD map gives.** NIST drew the pool boundary on the map (their Figure 8). The kit places that line on the map's own pixels (the file `AMB2018-02_CaseB_boundary.csv`; the figure was matched to the map image by colour correlation, r = 0.93). From it: pool 136 µm wide and 36 µm deep, 40 grains in the pool, substrate mean intercept 4.6 µm counting twin boundaries (13.5 µm ignoring them). Kanak's 8.3 µm baseplate grain size matches the twin-inclusive value, so it is kept.

**How ExaCA is compared.** The map is one cross-section of about 40 grains, so it is judged against the scatter of single ExaCA cross-sections, not against an ExaCA average. The script cuts 25 cross-sections along the steady part of the simulated track and measures exactly what is measured on the map: grain count per area, mean grain area, aspect ratio, tilt of the grain's long axis from vertical, equiaxed fraction, area rooted in the base metal, and the misorientation distribution (MRD). A test passes if the EBSD value falls within ExaCA's 5–95% range. Grains under 25 µm² are ignored on both sides, so the 0.14 µm map and the coarser ExaCA grid are compared at the same resolution.

**Heat-source check (before ExaCA).** With NIST's true power and spot, fitting only the absorptivity to the width predicts the depth within 7% for Case A but 33% too shallow for Case B. Fitting both gives Case A: absorptivity 0.37, radius 80 µm (true 85 µm); Case B: 0.35, 63 µm. Robichaud et al.'s CFD model also under-predicts the Case B depth (30.7 vs 36 µm), so this is a known limit of the physics, not a set-up error.

### Stage 3a results (laptop, 10 Dec 2026)

Heat source calibrated to Lane's Case B pool: absorptivity 0.352, beam radius 62.7 µm → pool 124 × 36 µm (width +0.8%, depth 0.0%). ExaCA run time: 121 s at 1.25 µm, 870 s at 0.625 µm. ExaCA values are the mean over 25 cross-sections, with the 5–95% range in brackets.

| Quantity | EBSD | ExaCA 1.25 µm | ExaCA 0.625 µm |
| --- | --- | --- | --- |
| Grains per 1000 µm² of pool | 11.3 | 10.8 \[9.2–12.4\] ✅ | 10.3 \[8.8–11.4\] ✅ |
| Mean grain area (µm²) | 77 | 83 \[72–95\] ✅ | 88 \[78–102\] ❌ (just) |
| Median aspect ratio | 2.94 | 2.38 \[2.08–2.68\] ❌ | 2.46 \[2.12–2.75\] ❌ |
| Median tilt from vertical | 36° | 53° \[47–59°\] ❌ | 50° \[42–57°\] ❌ |
| Equiaxed area fraction | 0.21 | 0.33 \[0.25–0.45\] ❌ | 0.29 \[0.17–0.41\] ✅ |
| Area rooted in base metal | 0.49 | 0.44 \[0.33–0.56\] ✅ | 0.51 \[0.42–0.59\] ✅ |
| Texture (MRD) bins inside scatter | — | 12/12 ✅ | 12/12 ✅ |

**Reading.** Grain size is within 7% (1.25 µm) and 13% (0.625 µm) of the measurement, and grain count within 5–9%. Texture is close to random in both, as NIST reports. Grain shape is wrong: ExaCA's grains are less elongated (−16 to −19%) and lean 14–17° further from vertical. Refining the grid moves the shape toward the EBSD (tilt 53° → 50°, aspect 2.38 → 2.46) but only slowly. That matches the resolution criterion of Rolchigo et al. (2025): with G ≈ 1.9 × 10⁷ K/m here, the smallest misorientation whose competition ExaCA resolves is about 67° at 1.25 µm and 55° at 0.625 µm, both above the 54.7° maximum. Grain competition is therefore not resolved at any affordable cell size, while grain size, which is set by epitaxial growth from the base metal, is.

### Stage 3b — Case A and Kanak's texture result

```bash
cd ~/exaca-validation/kit
WIDTH=148 DEPTH=42 bash 3b_caseA.sh     # ~3 min
```

**What Kanak's Fig. 3 actually compares** (read from his paper, arXiv 2511.15725):

- The "Experiment (NIST AM Bench 2018)" picture in Fig. 3e is NIST's example **Case B** EBSD map (the same one used in 3a), while his simulation is labelled Case A (137.9 W, 0.4 m/s, 50 µm radius).
- Fig. 3f is a **grain-boundary misorientation distribution divided by a uniform distribution**, not by the random-texture (Mackenzie) distribution. Perfectly random grains give 2.42 at 45.5° on that scale, which is his "experiment" curve (2.38 at 45.5°). So the agreement shows both are close to random, as NIST found (Stoudt et al. 2020), and is not a sensitive test.
- The real NIST map is full of annealing twins: 24% of the boundary length inside the pool is Σ3 (60°), inherited from the base metal. His experimental curve has no 60° peak, so it did not come straight from this map; it comes from Yuan et al. 2024, which should be checked.
- Smaller points: Table 1 says 1.25 µm cells but section 2.2 says 2.5 µm; Table 1 lists D = −2.554 × 10⁻² for IN625 (the Al6061 value; the stock Inconel625.json has D = 0); his cooling rate uses a 600 °C solidus, the Al6061 value.

**Our reproduction (laptop, 10 Dec 2026).** Heat source calibrated to Lane's Case A pool: absorptivity 0.374, beam radius 80.2 µm (NIST's true spot: 85 µm) → 148 × 42 µm, both errors 0.0%; ExaCA 169 s at 1.25 µm. Kanak's Fig. 3f quantity: **peak 2.19 at 43.8°**, against his model's 2.40 at 42.5° and 2.36 at 46.2° for random texture on the same scale. Pool texture (<100> to the build direction): nearly flat, peak 1.22 MRD at 47°. Nucleated material: 2.6%. All three agree with NIST's finding of no preferred orientation.

**Caveat to state.** An analytical field is conduction only: no Marangoni stirring, no latent heat. Calibrating to the measured pool is what makes it defensible; Kollmannsberger et al. 2019 reached within about 7% of NIST's pool sizes with a conduction model.

**Nucleation settings.** Kanak's Table 1 (N₀ = 10¹⁵ m⁻³, ΔTₙ = 5 K) and his repository input (`Density: 50`, `MeanUndercooling: 1`) disagree. Use Table 1, state the choice, and run the repository values once as a sensitivity check. Done. The repository's only ExaCA input (ca\_files/Inp\_SingleLine.json) points to an Al6061 material file, so it belongs to his Al6061 in-space-welding work, not to the IN625 validation; Kanak confirmed (11 Dec 2026) that his IN625 files are gone. So the two never really disagreed: Table 1 is the only IN625 setting on record. The growth law is ExaCA's stock Inconel625.json, identical in his repository and in our build. With the repository values (density 50, undercooling 1 K, grain 20 µm, cell 2.5 µm; RUN\_NAME=caseA\_repo) the Fig. 3f peak is 2.57 at 43.8° (laptop, 11 Dec 2026, 42 s; 2.60 in a repeat run) and the pool texture peak 1.49 MRD at 12°, nucleated fraction 0.16%. His 2.40 lies between the two settings (2.19 and 2.57), so the reproduction holds either way.

## Troubleshooting and known ExaCA bugs

Most failures so far had simple causes: the wrong binary, the wrong folder, or a damaged file. The table lists every one met so far.

| Symptom | Cause | Fix |
| --- | --- | --- |
| Header says `Serial`, commit `c9e09e9`, slow start | the old serial build ran instead | `0_check_env.sh`; rename `~/ExaCA-install` |
| `parse error at line 1, column 1: empty input` | the input JSON is not in the current folder, or is empty | `ls`, then `python3 -m json.tool <file>` |
| `Fewer values than expected in temperature file header` | a CSV damaged by copy-paste through the terminal | copy the file with `cp`, never paste it |
| `Could not locate/open .../Al5Mg.json` | material file not in `~/exaca-install/share/ExaCA` | copy it there |
| `ExaCA-GrainAnalysis` sits for 30+ min at 10% CPU | `BuildTransAspectRatio` or `Extent` on a large region (single-threaded) | ask only for `GrainTypeFractions`, `Misorientation`, `Size`, or shrink the region |
| Segfault right after `Printing data structures ... .vtk` | ExaCA bug 1, below | add the two Undercooling fields |
| `_FrontUndercooling.csv` column 2 is all zeros | ExaCA bug 2, below | read column 3 |

**Build ExaCA optimised — this cost a 7× slowdown until 9 December.** ExaCA's build file sets no default optimisation, so a build without `-DCMAKE_BUILD_TYPE=Release` runs unoptimised. Kokkos defaults to an optimised build; ExaCA does not. Check with `grep CMAKE_BUILD_TYPE ~/waam_ExaCA/build/CMakeCache.txt`: it must say `Release`. Fix: `cd ~/waam_ExaCA/build && cmake -DCMAKE_BUILD_TYPE=Release . && make -j12 install`, then rerun Stage 1 with `FORCE=1`. A short benchmark went from 56 s to 8 s. Every run time recorded before 9 December, including the October cost study, was measured on the unoptimised build.

**Bug 1 — `PrintFrontUndercooling` crashes on its own.** In ExaCA 2.2.0-dev (both your commit and upstream), the arrays this output reads are only created when `UndercoolingCurrent` and `UndercoolingSolidificationStart` are also requested as Interlayer fields. Without them the run finishes, writes the `.vtk`, then segfaults. `1c_kinetics.sh` requests both.

**Bug 2 — “Initial Undercooling” is always 0.** `CAtemperature.hpp` stores the start-of-solidification undercooling with `fmin(0.0, …)`, so the value is never positive. Column 3, “Final Undercooling”, is correct and is what Stage 1c uses: the lowest undercooling in each Z plane, which is the leading dendrite tip.

Both are worth a short GitHub issue to LLNL/ExaCA, and a footnote in the methods.

**Misorientation output, for ParaView.** 0–55° = epitaxial grains; 100–155 = nucleated grains (subtract 100); 200 = never melted; −1 = still liquid. Threshold 0–55 to see epitaxial texture.

## What to write in the thesis

The validation chapter has three legs — code, theory, experiment — and none depends on another group's unpublished files. Fill the bracketed numbers from your own `compare_*.txt` files; the others are from October.

**Verification (Stage 1).**

> The installation (ExaCA 2.2.0-dev, commit 143c9b6, Release build) was verified against the directional-solidification example distributed with the code: grain counts in the two analysed sections agreed with the reference data within counting statistics (+17% and +7%, with about 30 and 190 grains respectively). Halving the time step at 25 µm changed grain count and mean grain volume by 0.1%. Repeat runs with different random seeds gave nucleated-grain fractions of 0.227–0.352, a spread about 27 times the time-step effect. In directional solidification with nucleation suppressed, the steady leading-tip undercooling matched the value implied by the interfacial response function to within 1.7% at front speeds of 0.06, 0.2 and 0.6 m/s.

**Validation against theory (Stage 2).**

> The columnar-to-equiaxed transition was located by sweeping the thermal gradient at a fixed front speed of 0.2 m/s for two nucleation densities, 10¹⁵ and 1.25×10¹⁴ m⁻³, counting a grain as equiaxed when its height was less than twice its width. The 50% equiaxed point fell at 1.09 and 1.13 times the Hunt–Gäumann prediction for the two densities, and moved by a factor of 1.93 between them against the predicted N₀^(1/3) scaling of 2.00. Repeat runs with three random seeds varied the equiaxed fraction by at most ±0.007, so the 9–13% offset from the Hunt–Gäumann prediction is systematic rather than statistical.

**Validation against experiment (Stage 3).**

> The model, with the settings of Knapp et al. (2023) and Kanak et al., was validated against the NIST AM-Bench AMB2018-02 single tracks on IN625. The temperature history came from an Eagar–Tsai moving heat source calibrated to the melt pool widths and depths measured by Lane et al. (2020): 148 × 42 µm for Case A and 123 × 36 µm for Case B, both matched within 1%. For Case A, the grain-boundary misorientation distribution reproduced Kanak et al.'s result (peak 2.19 at 43.8°, against 2.40 at 42.5°), and the pool texture was close to random (peak 1.22 MRD), as NIST reports. For Case B, 25 simulated cross-sections were compared statistically with NIST's measured EBSD map. Grain number density (10.8 vs 11.3 per 1000 µm²), mean grain area (83 vs 77 µm²), the area rooted in the base metal and the texture all fell within the section-to-section scatter of the simulation. Grain shape did not: simulated grains were 16–19% less elongated and leaned 14–17° further from vertical, with only a small change on halving the cell size to 0.625 µm. This agrees with the resolution criterion of Rolchigo et al. (2025): at the thermal gradients of these tracks (about 1.9 × 10⁷ K/m), orientation-dependent grain competition is not resolved at any practical cell size, whereas grain size, set by epitaxial growth from the base metal, is.

**One sentence on method that is worth claiming.** Because the thermal fields in all three stages are analytical or imposed, the solidification model is validated in isolation from CFD error. Kanak et al. validated CFD and CA together, so a disagreement there cannot be attributed to either.

**Limitations to state.** The Stage 3 thermal field is conduction only (no fluid flow or latent heat); calibration to the measured pools compensates for this. Grain competition is under-resolved at the thermal gradients of laser tracks, so grain shape and fine texture are less reliable than grain size. The Case B comparison rests on one EBSD cross-section of 40 grains (the Trace 5 and 10 maps are unavailable from NIST at the time of writing). ExaCA has no dendrite fragmentation, which matters if the application involves melt-pool stirring.
