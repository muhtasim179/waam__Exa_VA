# Validation of the ExaCA cellular automaton model for laser-track solidification of IN625

Dec 11, 2026 · @Fahim

## Abstract

The cellular automaton (CA) code ExaCA was validated for single-track laser solidification of IN625, independently of any computational fluid dynamics (CFD) model. The validation has three tiers. First, code verification: reproduction of the developers' reference case, time-step and random-seed convergence, and growth kinetics against the material's interface response function. Second, the columnar-to-equiaxed transition (CET) was compared against the Hunt–Gäumann analytical criterion. Third, the model was compared with measurements of the NIST AM-Bench AMB2018-02 single laser tracks.

The thermal history came from an Eagar–Tsai moving heat source calibrated to the measured melt-pool width and depth. This isolates the solidification model from CFD error.

For Case B, 25 simulated transverse sections were compared statistically with NIST's electron backscatter diffraction (EBSD) map. Four quantities fell within the 5–95% section-to-section scatter of the simulation: grain number density (10.8 vs 11.3 grains per 1000 µm²), mean grain area (83 vs 77 µm²), the base-metal-rooted area fraction, and the texture in all 12 orientation bins. Grain shape did not match: simulated grains were 16–19% less elongated and leaned 14–17° further from vertical. Halving the cell size changed this only slightly.

For Case A, the grain-boundary misorientation distribution reproduced the published model result of Kanak et al. (peak 2.19 at 43.8° against 2.40 at 42.5°). Alternative nucleation and substrate settings gave 2.57, bracketing the published value.

The grain-shape discrepancy agrees with the resolution criterion of Rolchigo et al. (2025): at the thermal gradients of these tracks (about 1.6–1.9 × 10⁷ K/m), orientation-dependent grain competition is not resolved at practical cell sizes. Grain size, which is set by epitaxial growth from the base metal, is resolved.

## 1. Introduction

Cellular automaton models predict the grain structure of fusion-based additive manufacturing (AM) from the temperature history of the melt pool. Most follow the decentred-octahedron method of Rappaz and Gandin (1993) and Gandin and Rappaz (1997). Each cell is liquid or belongs to a grain, and each grain's octahedral envelope grows along its ⟨100⟩ directions at a speed set by the local undercooling. ExaCA (Rolchigo et al., 2022; Rolchigo et al., 2025a) is an open-source, performance-portable implementation built on Kokkos (Trott et al., 2022). It takes the temperature history from any external thermal model.

The ExaCA developers have compared the code with AM experiments several times, but mostly by eye. Rolchigo et al. (2022) compared grain maps and pole figures with the AM-Bench 2018-01 builds. Knapp et al. (2023) simulated the AM-Bench 2018-02 single laser tracks on IN625 and judged a simulated transverse section against an EBSD map to "agree well". Rolchigo et al. (2024) mapped texture-selection regimes against AM-Bench 2018-01. Rolchigo et al. (2025c) ran an ensemble of 125 simulations against one EBSD section and reported qualitative agreement, with a non-unique band of nucleation parameters. Separately, Rolchigo et al. (2025b) showed that at the large thermal gradients of laser AM, CA predictions of grain competition depend on cell size, and derived a criterion for the smallest misorientation whose competition is resolved.

Kanak et al. (2025) coupled an open-source CFD solver (laserbeamFoam) to ExaCA and validated the chain on AM-Bench 2018-02 Case A. In that work CFD and CA were validated together, so a disagreement cannot be attributed to either one.

This chapter validates ExaCA on its own, before it is coupled to the magneto-thermo-hydrodynamic (MTHD) CFD solver of this thesis. Every thermal field used for comparison with theory or experiment is analytical or imposed, so any error in grain structure there belongs to the solidification model or its inputs. The contributions are:

1. A verification hierarchy: reproduction of the developers' reference case, convergence in time step and random seed, and growth kinetics against the interface response function (IRF).
2. A test of the columnar-to-equiaxed transition (CET) against the Hunt–Gäumann criterion, including how it scales with nucleation density.
3. A quantitative, statistical comparison of simulated transverse sections with NIST's measured EBSD map of an AM-Bench single track. Prior work on these tracks compared them only by eye.
4. A diagnosis of the remaining discrepancy, in grain shape, using the resolution criterion of Rolchigo et al. (2025b).

## 2. Model description

### 2.1 Cellular automaton

ExaCA solves for grain structure on a uniform cubic grid of cell size Δx. A cell is liquid, solid, or on the solid–liquid interface. Interface cells carry an octahedral envelope aligned with their grain's ⟨100⟩ directions. The envelope grows each time step Δt by V(ΔT)·Δt, where ΔT is the local undercooling below the liquidus. A liquid neighbour captured by the envelope joins the grain, and a new octahedron is placed in it by the decentred-octahedron rule (Gandin and Rappaz, 1997). Each grain receives one of 10,000 cubic orientations drawn uniformly from orientation space.

The front speed follows a cubic interface response function:

```latex
V(\Delta T) = A\,\Delta T^{3} + B\,\Delta T^{2} + C\,\Delta T + D
```

For IN625 the coefficients are those distributed with ExaCA (`Inconel625.json`): A = −1.0302 × 10⁻⁷ m s⁻¹ K⁻³, B = 1.0533 × 10⁻⁴ m s⁻¹ K⁻², C = 2.2196 × 10⁻³ m s⁻¹ K⁻¹ and D = 0. The same values appear in Knapp et al. (2023) and Kanak et al. (2025).

### 2.2 Nucleation and substrate

Heterogeneous nucleation sites are placed at random in the liquid with density N₀. Each site is given a nucleation undercooling drawn from a Gaussian distribution with mean ΔTₙ and standard deviation σ. A site becomes a new grain when its local undercooling exceeds that value while it is still liquid. The unmelted substrate is filled with grains of mean size S₀, and the melt pool grows epitaxially from them.

### 2.3 Thermal input

ExaCA reads the temperature history in its FromFile format. For each cell that melts, the file gives the time of melting, the time of the liquidus crossing on cooling, and the cooling rate at that crossing. Between those events the cell's temperature falls linearly from the liquidus. This format decouples ExaCA from the thermal model. The comparisons with theory and experiment (Sections 4.3, 5 and 6) use imposed directional fields or an analytical moving heat source, never CFD.

### 2.4 Parameters and code version

All simulations used ExaCA 2.2.0-dev (commit 143c9b6) built with Kokkos on the OpenMP back end in Release mode. Table 1 lists the IN625 parameters for the AM-Bench comparison. They are those of Knapp et al. (2023), which Kanak et al. (2025) also used.

**Table 1.** ExaCA parameters for IN625 single tracks.

| Parameter | Symbol | Value | Source |
| --- | --- | --- | --- |
| Cell size | Δx | 1.25 µm (0.625 µm resolution check) | Knapp et al. (2023) |
| Nucleation density | N₀ | 10¹⁵ m⁻³ | Knapp et al. (2023) |
| Mean nucleation undercooling | ΔTₙ | 5 K | Knapp et al. (2023) |
| Nucleation undercooling standard deviation | σ | 0.5 K | Knapp et al. (2023) |
| Mean substrate grain size | S₀ | 8.3 µm | Knapp et al. (2023) |
| Liquidus temperature | Tₗ | 1623 K | Gan et al. (2019) |
| Solidus temperature | Tₛ | 1563 K | Gan et al. (2019) |
| Interface response function | V(ΔT) | cubic, coefficients above | ExaCA `Inconel625.json` |

## 3. Validation strategy

The tests run from code checks with exact answers to comparison with a real experiment (Table 2). Each tier must pass before the next is meaningful. Pass criteria were fixed before the runs.

**Table 2.** Validation hierarchy.

| Stage | Question | Reference | Metric | Pass criterion |
| --- | --- | --- | --- | --- |
| 1a | Does this build reproduce the developers' example? | LLNL reference output (ExaCA-Data) | grain count and mean area in XY and XZ sections | within 1.5× the counting noise |
| 1b | Is the time step converged? How large is seed noise? | same run at Δt/2 and other seeds | grain count, mean volume, texture, nucleated fraction | < 5% change on halving Δt; any change smaller than seed spread |
| 1c | Does the front grow at the IRF speed? | root of V(ΔT) = R/G | steady tip undercooling | within −5% to +10% |
| 2 | Is the CET where theory places it? | Hunt (1984); Gäumann et al. (2001) | G at 50% equiaxed; its shift with N₀ | within 2× of theory; shift 2.0× within 25% |
| 3a | Do grains match a measured track? | NIST EBSD map, AMB2018-02 Case B (Stoudt et al., 2020) | seven section statistics | EBSD inside the 5–95% range of 25 simulated sections |
| 3b | Is a published model result reproduced? | Kanak et al. (2025), Case A | grain-boundary misorientation distribution; texture | peak position and height comparable to the published model |

## 4. Verification

### 4.1 Reproduction of the developers' reference case

The build reproduced the developers' directional-solidification example within counting noise (Table 3). The case is a 200 × 200 × 200 µm block of IN625 with G = 5 × 10⁵ K/m and cooling rate 3 × 10⁵ K/s. Grains were counted in the XY and XZ sections and compared with the reference output published in the ExaCA-Data repository.

The reference was produced by an older ExaCA version, which draws a different random-number sequence. Individual grains therefore differ, and only statistics are comparable. The counting noise of a section with N grains is about 1/√N: about 18% for 30 grains and 7% for 190.

**Table 3.** Stage 1a: this build against the reference output.

| Section | Quantity | This work | Reference | Difference | Counting noise |
| --- | --- | --- | --- | --- | --- |
| XY | grains | 35 | 30 | +17% | 18% |
| XY | mean grain area (cells) | 1131 | 1333 | −15% | 18% |
| XZ | grains | 199 | 186 | +7% | 7% |
| XZ | mean grain area (cells) | 199 | 215 | −7.5% | 7% |

### 4.2 Time step and random seed

Halving the time step from 2 µs to 1 µs changed grain count and mean grain volume by 0.1% (Table 4). The input was an early WAAM thermal history from the thesis CFD model, used only as a realistic transient field, at Δx = 25 µm. Its physical accuracy plays no role in this test.

The random seed matters far more than the time step. At fixed Δt, three seeds gave nucleated-grain fractions of 0.352, 0.227 and 0.267. That spread (0.125) is about 27 times the time-step effect (0.005). A single run therefore cannot resolve small differences between cases, and comparisons in this work use several seeds or many sections.

**Table 4.** Stage 1b: time-step convergence.

| Quantity | Δt = 2 µs | Δt = 1 µs | Change |
| --- | --- | --- | --- |
| grains | 4675 | 4678 | +0.1% |
| mean grain volume (µm³) | 970,270 | 969,650 | −0.1% |
| mean misorientation of ⟨100⟩ to Z (°) | 20.59 | 20.27 | −1.6% |
| nucleated-grain fraction | 0.352 | 0.357 | +1.3% |

### 4.3 Growth kinetics

In steady directional solidification the front must travel at V = R/G, and the leading dendrite tip must sit at the undercooling where the IRF gives that speed. ExaCA reproduced that undercooling within 1.7% at three speeds (Table 5). The test used a 60 × 60 × 400 µm column of IN625 at Δx = 1 µm with nucleation switched off, so only the growth law acts.

A grain whose ⟨100⟩ axis is tilted by θ from the gradient must grow at V/cos θ to keep up. The leading tip therefore sits at or slightly above the IRF value, which is the sign observed.

**Table 5.** Stage 1c: steady tip undercooling against the IRF.

| Front speed V (m/s) | IRF ΔT (K) | ExaCA ΔT (K) | Difference |
| --- | --- | --- | --- |
| 0.06 | 15.62 | 15.89 | +1.7% |
| 0.2 | 34.75 | 35.11 | +1.0% |
| 0.6 | 67.63 | 67.54 | −0.1% |

## 5. Columnar-to-equiaxed transition

ExaCA placed the CET within 13% of the Hunt–Gäumann prediction, and an 8-fold reduction in nucleation density moved it by 1.93× against the predicted 2.00×. This tests the nucleation-versus-growth competition that any external field acting on the melt pool would change.

### 5.1 Theory

Hunt (1984), in the form of Gäumann et al. (2001), gives the equiaxed volume fraction φ ahead of a columnar front:

```latex
\phi = 1 - \exp\left[-\frac{4\pi N_0}{3}\left(\frac{\Delta T_c}{(n+1)\,G}\right)^{3}\left(1-\left(\frac{\Delta T_n}{\Delta T_c}\right)^{n+1}\right)^{3}\right]
```

Here ΔT\_c is the columnar tip undercooling, n the local exponent of the growth law (ΔT ∝ V^(1/n)), and ΔTₙ the nucleation undercooling. At V = 0.2 m/s the IN625 IRF gives ΔT\_c = 34.75 K and n = 1.59; ΔTₙ = 5 K as in ExaCA. Because φ depends on N₀ only through N₀/G³, an 8-fold change in N₀ shifts the transition gradient by exactly 8^(1/3) = 2.00. That ratio does not depend on Hunt's approximate prefactor, so it is the sharper test. Rolchigo et al. (2021) used a similar comparison for an earlier ExaCA version.

### 5.2 Set-up

Each run was a 100 × 100 × 300 µm column of IN625 at Δx = 1 µm, solidifying upward at fixed V = 0.2 m/s with R = G·V. G was swept over six values for two nucleation densities: N₀ = 10¹⁵ m⁻³ (sweep A) and 1.25 × 10¹⁴ m⁻³ (sweep B). The time step was the smaller of a front advance of 0.02 cells and a temperature drop of 0.1 K per step, so nucleation timing stays resolved at high cooling rates.

The equiaxed fraction was measured in the steady upper half of the column (z = 150–285 µm), away from the start-up transient. A grain was counted as equiaxed if its height was less than twice its width. Counting every nucleated grain as equiaxed instead put the transition 2.5× too high. Well-aligned nuclei overtake the columnar front and then grow as columns 4–6 times taller than wide. ExaCA's nucleated-grain fraction is therefore not an equiaxed fraction.

### 5.3 Results

**Table 6.** Stage 2: gradient at 50% equiaxed fraction. Sweep A used three seeds per point, sweep B one.

| Quantity | Sweep A, N₀ = 10¹⁵ m⁻³ | Sweep B, N₀ = 1.25 × 10¹⁴ m⁻³ |
| --- | --- | --- |
| G at φ = 0.5, ExaCA (K/m) | 2.65 × 10⁶ | 1.37 × 10⁶ |
| G at φ = 0.5, theory (K/m) | 2.43 × 10⁶ | 1.21 × 10⁶ |
| ExaCA / theory | 1.09 | 1.13 |
| Largest seed-to-seed scatter in φ | ±0.007 | — |

The shift between sweeps was 1.93× in ExaCA against 2.00× in theory, 4% apart. The small offset from theory is real, not seed noise: at G = 2 × 10⁶ K/m ExaCA gives φ = 0.755 ± 0.007 against 0.709. Figure 1 shows both sweeps against theory.

![Equiaxed fraction against thermal gradient, ExaCA against Hunt–Gäumann theory](figures/fig1_cet.png)

**Figure 1.** Equiaxed volume fraction against thermal gradient at V = 0.2 m/s for N₀ = 10¹⁵ m⁻³ (blue) and 1.25 × 10¹⁴ m⁻³ (red). Lines: Hunt–Gäumann theory. Circles: ExaCA, grains counted as equiaxed when height < 2 × width; sweep A points are three-seed means.

## 6. Validation against NIST AM-Bench AMB2018-02 single tracks

On NIST Case B, ExaCA matched the measured grain size, base-metal rooting and texture but not grain shape. On Case A it reproduced the published model result of Kanak et al. (2025).

### 6.1 Experiments

AMB2018-02 consists of single laser tracks on bare IN625 plate made on NIST's Additive Manufacturing Metrology Testbed (Lane et al., 2020; Levine et al., 2020). The beam diameter (D4σ) was 170 µm, a radius of 85 µm. Lane et al. (2020) measured the melt-pool width and depth from transverse sections, and Stoudt et al. (2020) characterised the grain structure by EBSD. Table 7 lists the two tracks used here.

### 6.2 Thermal model and calibration

The temperature field came from the Eagar–Tsai solution for a Gaussian source moving over a semi-infinite plate (Eagar and Tsai, 1983). Thermal properties were those of IN625 at the solidus from Gan et al. (2019): k = 30.06 W m⁻¹ K⁻¹, ρ = 8440 kg m⁻³, cₚ = 719.9 J kg⁻¹ K⁻¹, giving a diffusivity of 4.95 × 10⁻⁶ m²/s, with ambient temperature 295 K.

Absorptivity η and beam radius r₀ were fitted so that the model pool matched the measured width and depth (Table 7), following the calibration approach of Knapp et al. (2023). Conduction alone with the true 85 µm radius cannot match both: fitting width only leaves the depth 7% short for Case A and 33% short for Case B. The fitted radius therefore stands in for the missing Marangoni convection. The calibrated field was written directly onto the ExaCA grid, with a 15 µm unmelted margin around the pool.

**Table 7.** Tracks, measured pools and calibrated heat source.

| Track | Power (W) | Speed (m/s) | Measured width × depth (µm) | η | r₀ (µm) | Model width × depth (µm) | Model pool length (µm) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Case A | 137.9 | 0.4 | 148 × 42 | 0.374 | 80.2 | 148 × 42 | 235 |
| Case B | 179.2 | 0.8 | 123 × 36 | 0.352 | 62.7 | 124 × 36 | 264 |

On the trailing liquidus surface the median thermal gradient is about 1.6 × 10⁷ K/m (Case A) and 1.9 × 10⁷ K/m (Case B). The median cooling rate at the liquidus is about 2.6 × 10⁶ K/s for Case A.

### 6.3 EBSD processing

NIST's Case B transverse map (1218 × 890 points, step 0.14 µm) was segmented into grains at a 5° misorientation threshold, discarding grains below 25 µm². NIST's published melt-pool boundary (Stoudt et al., 2020) was registered onto the map pixels by image correlation (r = 0.93). The pool in this section is 136.3 µm wide and 35.5 µm deep and holds 40 grains.

The substrate mean linear intercept is 4.6 µm counting every boundary above 5°, and 13.5 µm with annealing twins ignored. Twins were identified as Σ3 boundaries by the Brandon criterion (Brandon, 1966). For a Poisson–Voronoi structure the mean intercept is 0.687 times ExaCA's mean grain size, so S₀ = 6.7 µm (twins as grains) or 19.6 µm (twins ignored) would reproduce the measured intercept. S₀ = 8.3 µm (Table 1) is close to the twin-inclusive value and was kept. Inside the pool, 24% of boundaries are Σ3 twins.

### 6.4 Statistical comparison method

The EBSD map is a single section, so it was compared with the scatter of single simulated sections, not with the simulation mean. Twenty-five transverse sections were taken along the steady part of the simulated track and processed exactly like the EBSD map. A metric passes if the EBSD value lies inside the 5–95% range of the 25 sections. The seven metrics, fixed before the comparison, were:

1. Grains per 1000 µm² of pool area.
2. Mean grain area.
3. Median grain aspect ratio (long to short axis).
4. Median tilt of the grain long axis from the build direction.
5. Equiaxed area fraction (grains with aspect ratio below 2).
6. Area fraction of grains rooted in the base metal within the section.
7. Texture: the distribution of the smallest angle between a grain's ⟨100⟩ and the build direction, in 12 bins from 0° to 55.5°, as multiples of a random distribution (MRD). This test passes if at least 80% of bins lie inside the section scatter.

### 6.5 Case B results

At Δx = 1.25 µm, four of seven metrics passed (Table 8). Grain number density, mean grain area, rooted fraction and texture lie inside the section scatter. Aspect ratio, tilt and equiaxed fraction lie outside. At 0.625 µm, four again passed: the equiaxed fraction moved inside the scatter and the mean area moved just outside it. Shape changed little with cell size: tilt fell from 53.0° to 50.4° against the measured 36.2°.

**Table 8.** Case B: EBSD against ExaCA sections (mean, with 5–95% range over 25 sections).

| Metric | EBSD | ExaCA, Δx = 1.25 µm | Result | ExaCA, Δx = 0.625 µm | Result |
| --- | --- | --- | --- | --- | --- |
| Grains per 1000 µm² | 11.30 | 10.77 \[9.20–12.41\] | pass | 10.30 \[8.79–11.37\] | pass |
| Mean grain area (µm²) | 77.3 | 82.6 \[71.5–94.9\] | pass | 87.5 \[78.1–101.9\] | fail |
| Median aspect ratio | 2.94 | 2.38 \[2.08–2.68\] | fail | 2.46 \[2.12–2.75\] | fail |
| Median tilt from vertical (°) | 36.2 | 53.0 \[47.4–58.8\] | fail | 50.4 \[42.3–56.9\] | fail |
| Equiaxed area fraction | 0.21 | 0.334 \[0.247–0.451\] | fail | 0.286 \[0.173–0.406\] | pass |
| Area rooted in base metal | 0.49 | 0.444 \[0.325–0.563\] | pass | 0.506 \[0.423–0.588\] | pass |
| Texture bins inside scatter | — | 12/12 | pass | 12/12 | pass |
| ExaCA run time (laptop) | — | 121 s |  | 870 s |  |

Simulated grains were 16–19% less elongated than measured and leaned 14–17° further from vertical. In the whole simulated pool, 97–98% of the melted volume grew epitaxially from the base metal, so nucleation plays a minor role in these tracks.

![EBSD map and ExaCA section of NIST Case B, IPF colouring](figures/fig2_sections.png)

**Figure 2.** Transverse sections of NIST AMB2018-02 Case B, coloured by inverse pole figure along the build direction. (a) Measured EBSD map with NIST's melt-pool boundary. (b) ExaCA mid-track section at Δx = 1.25 µm with the last melted cell outlined. Base metal is shown pale.

![Case B metrics, ExaCA divided by EBSD, at two cell sizes](figures/fig3_metrics.png)

**Figure 3.** Case B section metrics as ExaCA value divided by EBSD value, mean and 5–95% range over 25 sections, at Δx = 1.25 µm (dark) and 0.625 µm (light). Open markers: EBSD outside the simulated range. Texture (12/12 bins inside) is not shown.

### 6.6 Case A: reproduction of Kanak et al.

Kanak et al. (2025, Fig. 3f) plot the grain-boundary misorientation distribution of Case A, divided by a uniform distribution. Computed the same way over all boundary faces above 5° in mid-track sections, ExaCA gave a peak of 2.19 at 43.8° against their model's 2.40 at 42.5° (Table 9). Randomly oriented cubic grains give 2.36 at 46.2° on the same 2.5° bins (Mackenzie, 1958). Their experimental curve, peaking at 2.38 at 45.5°, coincides with this random distribution; its source is not documented in the paper.

Kanak et al.'s public repository contains no IN625 input file; its only ExaCA input is for an Al6061 study. As a sensitivity check, that file's settings (N₀ = 5 × 10¹³ m⁻³, ΔTₙ = 1 K, S₀ = 20 µm, Δx = 2.5 µm) were run on Case A. The peak rose to 2.57 at 43.8°. The published 2.40 lies between the two settings, so the reproduction does not depend on which was used. In both runs the pool texture was close to random, consistent with NIST's observations.

**Table 9.** Case A: grain-boundary misorientation distribution and texture.

| Run | Settings | Peak / uniform | Peak angle (°) | Texture peak (MRD) | Nucleated fraction |
| --- | --- | --- | --- | --- | --- |
| This work | Table 1 | 2.19 | 43.8 | 1.22 at 47° | 2.6% |
| This work, sensitivity | repository settings | 2.57 | 43.8 | 1.49 at 12° | 0.16% |
| Kanak et al. (2025), model | Table 1 | 2.40 | 42.5 | — | — |
| Random cubic orientations | Mackenzie (1958) | 2.36 | 46.2 | 1.00 | — |

![Case A grain-boundary misorientation distribution](figures/fig4_gbmd.png)

**Figure 4.** Case A grain-boundary misorientation distribution divided by a uniform distribution, with Table 1 settings. Dashed: random cubic orientations (Mackenzie, 1958). Markers: peaks reported by Kanak et al. (2025, Fig. 3f) for their model and experimental curve.

## 7. Discussion and limitations

### 7.1 Why size passes and shape fails

Grain size in these tracks is set by epitaxy: 97–98% of the melted volume grew from base-metal grains, so the number of grains crossing a section is inherited from S₀. Grain shape and tilt, in contrast, are set by competition between neighbouring grains: the grain whose ⟨100⟩ lies closest to the local gradient should outgrow the others. A CA model resolves that competition only if the grid can tell the orientations apart.

Rolchigo et al. (2025b) give the smallest ⟨100⟩ misorientation θ\_min for which competition is guaranteed to be resolved:

```latex
\theta_{\min} = \arccos\left[\left(\frac{d\,G\,\Delta x}{(V/a)^{1/b}} + 1\right)^{-b}\right]
```

Here V = a·ΔT^b is a power-law fit to the IN625 IRF (a = 0.00137, b = 1.42004), and d (between 1 and √3) depends on the direction of G relative to the grid. G and V were taken on the trailing liquidus surface of the calibrated fields (Table 10).

**Table 10.** θ\_min for the NIST tracks.

| Track | Median G (K/m) | Median isotherm speed (m/s) | Δx = 2.5 µm | 1.25 µm | 0.625 µm | 0.3125 µm |
| --- | --- | --- | --- | --- | --- | --- |
| Case A | 1.6 × 10⁷ | 0.17 | 78° | 69° | 56° | 44° |
| Case B | 1.9 × 10⁷ | 0.23 | 77° | 67° | 55° | 43° |

The largest possible misorientation between ⟨100⟩ and any direction is 54.7°. Above that, competition is grid-dependent for every grain. At Δx = 1.25 µm and 0.625 µm both tracks sit at or above this limit. The small change in shape between these cell sizes is therefore not convergence: neither resolves competition. Even at 0.3125 µm, θ\_min is still 43–44°. Each halving of Δx costs about 16 times more (eight times the cells, half the time step), so resolving competition is out of practical reach for these tracks. This is, to the author's knowledge, the first link between the θ\_min criterion and a measured error on a benchmark.

The sign of the error fits this explanation. With competition unresolved, poorly aligned grains are not eliminated, so grains stay shorter (lower aspect ratio) and keep more of their initial tilt. Rolchigo et al. (2024) also report that ExaCA misses some ⟨100⟩ grain selection in AM and attribute it to the octahedral envelope approximation.

### 7.2 Limitations

- **Conduction-only thermal model.** The Eagar–Tsai field has no Marangoni flow; the fitted beam radius absorbs its effect on pool shape. Pool size is matched, but the local G and V on the pool boundary may differ from a CFD field.
- **One measured section.** Case B rests on one EBSD map with 40 grains in the pool. The simulated sections give the model scatter, but not the section-to-section scatter of the real track.
- **Case A is compared with a model.** Kanak et al.'s input files are no longer available, and the source of their experimental curve is not documented. The Case A test therefore checks consistency with a published model and with the random distribution, not with a measurement.
- **Seed noise.** Single runs scatter more than many effects of interest (Section 4.2). Comparisons between cases need several seeds or sections.
- **Time-step test case.** Stage 1b used an early WAAM thermal field; the NIST track itself was tested only for cell size.
- **Scale.** The validated conditions are laser single tracks at G ≈ 10⁷ K/m. WAAM pools have far lower gradients. θ\_min should be recomputed for the application's G, V and Δx before shape statistics are trusted there.

## 8. Conclusions

1. The ExaCA build used in this thesis reproduces the developers' reference case within counting noise, is converged in time step (0.1% change on halving Δt), and grows dendrite tips at the IRF undercooling within 1.7%.
2. Random-seed scatter is about 27 times the time-step effect on the nucleated fraction. Any comparison between cases must use several seeds or many sections.
3. The CET lies within 9–13% of the Hunt–Gäumann prediction, and it shifts 1.93× for an 8-fold change in nucleation density against the predicted 2.00×. The equiaxed fraction must be measured by grain shape, not by grain origin.
4. On NIST AMB2018-02 Case B, grain number density, mean grain area, base-metal rooting and texture agree with the measured EBSD map within the section-to-section scatter of the simulation.
5. Grain shape does not agree: simulated grains are 16–19% less elongated and lean 14–17° further from vertical. The resolution criterion of Rolchigo et al. (2025b) shows that orientation-dependent competition is unresolved at every practical cell size for these gradients.
6. On Case A, the published grain-boundary misorientation result of Kanak et al. (2025) is reproduced under both the published settings and an alternative set (peaks 2.19 and 2.57 against 2.40).

ExaCA is therefore validated for grain size, epitaxial rooting, texture and the CET. Grain-shape statistics should be reported with the θ\_min criterion evaluated for the conditions simulated.

## References

Brandon, D.G., 1966. The structure of high-angle grain boundaries. *Acta Metallurgica* 14, 1479–1484. https://doi.org/10.1016/0001-6160(66)90168-4

Eagar, T.W., Tsai, N.-S., 1983. Temperature fields produced by traveling distributed heat sources. *Welding Journal* 62(12), 346s–355s.

Gan, Z., Lian, Y., Lin, S.E., Jones, K.K., Liu, W.K., Wagner, G.J., 2019. Benchmark study of thermal behavior, surface topography, and dendritic microstructure in selective laser melting of Inconel 625. *Integrating Materials and Manufacturing Innovation* 8, 178–193. https://doi.org/10.1007/s40192-019-00130-x

Gandin, Ch.-A., Rappaz, M., 1997. A 3D cellular automaton algorithm for the prediction of dendritic grain growth. *Acta Materialia* 45, 2187–2195. https://doi.org/10.1016/S1359-6454(96)00303-5

Gäumann, M., Bezençon, C., Canalis, P., Kurz, W., 2001. Single-crystal laser deposition of superalloys: processing–microstructure maps. *Acta Materialia* 49, 1051–1062. https://doi.org/10.1016/S1359-6454(00)00367-0

Hunt, J.D., 1984. Steady state columnar and equiaxed growth of dendrites and eutectic. *Materials Science and Engineering* 65, 75–83. https://doi.org/10.1016/0025-5416(84)90201-5

Kanak, R.I., Sanjana, T.H., Sarker, A., Saha, S., 2025. Process–microstructure coupling in reduced gravity laser welding via open-source multiphysics simulation framework. arXiv:2511.15725. https://arxiv.org/abs/2511.15725

Knapp, G.L., Coleman, J., Rolchigo, M., Stoyanov, M., Plotkowski, A., 2023. Calibrating uncertain parameters in melt pool simulations of additive manufacturing. *Computational Materials Science* 218, 111904. https://doi.org/10.1016/j.commatsci.2022.111904

Lane, B., Heigel, J., Ricker, R., Zhirnov, I., Khromschenko, V., Weaver, J., Phan, T., Stoudt, M., Mekhontsev, S., Levine, L., 2020. Measurements of melt pool geometry and cooling rates of individual laser traces on IN625 bare plates. *Integrating Materials and Manufacturing Innovation* 9, 16–30. https://doi.org/10.1007/s40192-020-00169-1

Levine, L., Lane, B., Heigel, J., Migler, K., Stoudt, M., Phan, T., Ricker, R., Strantza, M., Hill, M., Zhang, F., Seppala, J., Garboczi, E., Bain, E., Cole, D., Allen, A., Fox, J., Campbell, C., 2020. Outcomes and conclusions from the 2018 AM-Bench measurements, challenge problems, modeling submissions, and conference. *Integrating Materials and Manufacturing Innovation* 9, 1–15. https://doi.org/10.1007/s40192-019-00164-1

Mackenzie, J.K., 1958. Second paper on statistics associated with the random disorientation of cubes. *Biometrika* 45, 229–240.

Rappaz, M., Gandin, Ch.-A., 1993. Probabilistic modelling of microstructure formation in solidification processes. *Acta Metallurgica et Materialia* 41, 345–360. https://doi.org/10.1016/0956-7151(93)90065-Z

Rolchigo, M., Plotkowski, A., Belak, J., 2021. Sensitivity of cellular automata grain structure predictions for high solidification rates. *Computational Materials Science* 196, 110498. https://doi.org/10.1016/j.commatsci.2021.110498

Rolchigo, M., Reeve, S.T., Stump, B., Knapp, G.L., Coleman, J., Plotkowski, A., Belak, J., 2022. ExaCA: a performance portable exascale cellular automata application for alloy solidification modeling. *Computational Materials Science* 214, 111692. https://doi.org/10.1016/j.commatsci.2022.111692

Rolchigo, M., Coleman, J., Knapp, G., Plotkowski, A., 2024. Grain structure and texture selection regimes in metal powder bed fusion. *Additive Manufacturing* 81, 104024. https://doi.org/10.1016/j.addma.2024.104024

Rolchigo, M., Reeve, S.T., Stump, B., Coleman, J., Plotkowski, A., 2025a. ExaCA v2.0: a versatile, scalable, and performance portable cellular automata application for additive manufacturing solidification. Preprint, January 2025.

Rolchigo, M., Stump, B., Coleman, J., Reeve, S.T., Knapp, G.L., Plotkowski, A., 2025b. On the numerical sensitivity of cellular automata grain structure predictions to large thermal gradients and cooling rates. *Computational Materials Science* 249, 113648. https://doi.org/10.1016/j.commatsci.2024.113648

Rolchigo, M., Coleman, J., Carson, R., Titov, M., Reeve, S.T., Knapp, G., Plotkowski, A., Belak, J., Bement, M., Turner, J., 2025c. Establishing model credibility for process–microstructure–property relationships in additive manufacturing using exascale computing. Preprint, November 2025.

Stoudt, M.R., Williams, M.E., Levine, L.E., Creuziger, A., Young, S.A., Heigel, J.C., Lane, B.M., Phan, T.Q., 2020. Location-specific microstructure characterization within IN625 additive manufacturing benchmark test artifacts. *Integrating Materials and Manufacturing Innovation* 9, 54–69. https://doi.org/10.1007/s40192-020-00172-6

Trott, C.R., et al., 2022. Kokkos 3: programming model extensions for the exascale era. *IEEE Transactions on Parallel and Distributed Systems* 33(4), 805–817. https://doi.org/10.1109/TPDS.2021.3097283

### Software and data

- ExaCA: https://github.com/LLNL/ExaCA (commit 143c9b6 used here).
- ExaCA reference output for Stage 1a: the ExaCA-Data repository distributed by the ExaCA developers.
- Kanak et al. framework: https://github.com/kanak-buet19/isw\_cfd\_ca
- NIST AM-Bench 2018 data (AMB2018-02 EBSD map and melt-pool boundary): NIST AM-Bench data portal, as described by Stoudt et al. (2020).

Before submission, check page numbers against the publishers' pages, and replace the three preprints with their journal versions if they have since appeared.
