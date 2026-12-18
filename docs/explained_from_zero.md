# ExaCA validation explained, from zero

Dec 10, 2026 · @Fahim

## The whole story on one page

**The answer first:** the computer model ExaCA was tested in three steps, and it passed every test it should pass. It predicts how many grains form and how big they are in real metal correctly. It gets the shape of the grains only partly right, and the reason is known and published.

**What this document is.** This is a record of how the ExaCA model used in my thesis was checked, from the very first step to the final result. It explains every idea from zero, so someone who has never heard of ExaCA, grains or validation can follow it. Words in **bold** the first time are explained in the glossary near the end.

**The problem in one sentence.** My thesis uses a computer program called **ExaCA** to predict what the inside of metal looks like after it melts and freezes again, and before anyone can trust those predictions, the program has to be shown to give correct answers.

**What was done, in order:**

1. **Stage 0 – Is the computer ready?** Checked that ExaCA was installed correctly on my laptop. Along the way I found that it had been built in a slow “debug” mode; rebuilding it properly made it about 7 times faster.
2. **Stage 1 – Does the program work correctly?** Three checks: (1a) it reproduces the example its own developers published; (1b) its answers do not change when the time step is made smaller; (1c) the solid grows at exactly the speed its own rules say it should, within 2%.
3. **Stage 2 – Does it follow the known theory?** Metal can freeze as long column-shaped grains or as small round grains. A well-known theory (Hunt–Gäumann) says when each happens. ExaCA's switch from one to the other landed within 9–13% of the theory, for two different settings.
4. **Stage 3 – Does it match real metal?** The US National Institute of Standards and Technology (**NIST**) melted thin lines on a nickel-alloy plate with a laser and photographed the grains inside with a special microscope (**EBSD**). I simulated the same experiment with ExaCA:
   - **3b:** I repeated the published check by Kanak et al., the paper my supervisor recommended, and got almost the same answer (2.19 against his 2.40).
   - **3a:** I compared ExaCA's grains with NIST's real grain picture, number by number. The number of grains and their size matched (within 5–13%). Their crystal directions matched (both random). Their shape did not fully match: real grains are longer and stand more upright.

**Why the shape does not match.** The developers of ExaCA showed in a 2025 paper that, when the temperature changes very sharply over a short distance (as it does under a laser), ExaCA's grid of small boxes is too coarse to decide correctly which grain wins when two grains compete. Grain size does not depend on that competition, so it comes out right; grain shape does depend on it, so it comes out partly wrong. This is a known limit of the method, not a mistake in my work.

**Final verdict.** ExaCA, with the settings used by Kanak et al., is verified (it does what its equations say) and validated for grain number, grain size and texture against real NIST data. Grain shape carries a known, cited limitation. The model is ready to be used for the thesis application.

## Part 1 – The basic ideas, from zero

**Metal is made of tiny crystals called grains.** If you polish a piece of metal and look at it under a strong microscope, you do not see one smooth material. You see a patchwork, like a crazy-paving floor or a map of countries. Each patch is a **grain**.

**Inside a grain, atoms stand in a perfect pattern.** Think of a grain as a box of oranges stacked neatly in rows. Inside one box, every row points the same way. The next box (the next grain) has its rows pointing a different way. The line where two boxes meet is a **grain boundary**. The direction the rows point is the grain's **orientation**.

**How grains are born: freezing.** Liquid metal has no pattern; the atoms move freely, like people in a crowd. When it cools and freezes, atoms start joining a pattern. Freezing starts from a few spots and spreads outward, like ice spreading across a pond. Each starting spot grows into one grain. Where two growing grains meet, they stop, and a boundary forms.

**Two ways a grain can start.**

- **Growing from old solid (epitaxial growth).** When metal is melted on top of solid metal, the solid underneath already has grains. The freezing liquid simply continues those grains upward, copying their orientation, like new bricks laid on an old wall following its pattern.
- **Starting fresh in the liquid (nucleation).** Sometimes a brand-new grain appears inside the liquid itself, on a tiny speck of dust or impurity. It gets a random new orientation.

**Two shapes of grain.**

- **Columnar grains** are long and thin, like pencils or tree trunks. They form when heat flows strongly in one direction: the grain keeps growing toward the hot liquid.
- **Equiaxed grains** are roughly round, about as wide as they are tall. They form when many new grains start in the liquid and block each other.
- The change from one shape to the other is called the **columnar-to-equiaxed transition**, or **CET**.

**Grains grow fastest in certain directions.** In metals like nickel alloys and aluminium (which have a **cubic** crystal pattern), each grain grows fastest along its **⟨100⟩ directions**: the six directions along the edges of a cube (up, down, left, right, forward, back). Picture a grain as a small cube that grows as tree branches poking out of its six faces. Those branches are called **dendrites**.

**Competition between grains.** When many grains grow side by side toward the heat, the ones whose fast ⟨100⟩ direction points most nearly toward the heat win. They grow ahead and crowd out the others, like runners in a race where some runners face the finish line and others are turned sideways. This is called **grain competition** or **grain selection**.

**Microstructure = the whole picture.** The sizes, shapes and orientations of all the grains together are called the **microstructure**.

**Why anyone cares.** Microstructure decides how strong, tough and long-lasting a metal part is. Long columnar grains can make a part stronger in one direction than another. Small round grains usually make a part tougher and more even. So predicting microstructure means predicting how good a part will be, before making it.

**Texture.** If most grains in a piece of metal point the same way, the metal has a **texture** (like a field of wheat all leaning one way). If they point in every direction equally, the texture is **random**.

**Additive manufacturing (3D printing of metal).** In my thesis, metal parts are built layer by layer by melting metal with a heat source (an electric arc or a laser) that moves along a path. Every pass makes a small moving pool of liquid metal, the **melt pool**, which freezes right behind the heat source. Each pass creates its own grains. That is why predicting grains in 3D-printed metal is important, and hard.

## Part 2 – What ExaCA is and how it works inside

**ExaCA is a free computer program that grows grains on a grid of tiny boxes.** It was written at two US national laboratories (Oak Ridge and Lawrence Livermore). The name means “**Exa**scale **C**ellular **A**utomaton”. *Exascale* means it can run on the world's biggest supercomputers; *cellular automaton* is the method, explained below. My version is 2.2.0-dev (code version 143c9b6).

**A cellular automaton, explained with a game.** Imagine a huge sheet of graph paper. Each little square (a **cell**) is either liquid, solid, or “growing”. Every tick of the clock, the program looks at each cell and applies a few simple rules, such as “if a growing grain reaches you, you become part of that grain”. Repeating these simple rules millions of times produces the whole grain pattern. ExaCA does this in 3D, with little cubes instead of squares. In my runs each cube (the **cell size**) is 0.625 to 2.5 micrometres wide – about 40 to 160 times thinner than a human hair.

**How a grain grows in ExaCA.** Each growing cell carries an invisible eight-sided shape (an **octahedron**, like two pyramids glued base to base) whose six tips point along the grain's six ⟨100⟩ directions. The octahedron gets bigger every time step. When it grows big enough to swallow the centre of a neighbouring liquid cell, that neighbour joins the grain and gets its own octahedron. This trick (the “decentred octahedron” method of Gandin and Rappaz) lets the grain grow fastest along its ⟨100⟩ directions, as real grains do, even though the grid itself is made of square boxes.

**How fast does it grow? The growth law.** Liquid metal can be cooled a little below its freezing point before it freezes. That extra coldness is the **undercooling** (written ΔT, in kelvin). The colder the liquid is below freezing, the faster the solid tip grows. The rule that turns undercooling into growth speed is the **interfacial response function (IRF)**. For the nickel alloy IN625 it is a simple curve stored in ExaCA's file `Inconel625.json`:

```latex
V = A\,\Delta T^{3} + B\,\Delta T^{2} + C\,\Delta T
```

with A = −1.0302 × 10⁻⁷, B = 1.0533 × 10⁻⁴ and C = 2.2196 × 10⁻³ (V in m/s, ΔT in K). For example, 15.6 K of undercooling gives a speed of 0.06 m/s, and 34.8 K gives 0.2 m/s.

**How new grains start: the nucleation rule.** ExaCA scatters possible starting spots (“seeds”) through the liquid. Each seed has a trigger temperature: when the liquid around it gets cold enough, a new grain is born there with a random orientation. Three numbers control this:

| Setting | Symbol | What it means | Value used (Kanak et al.) |
| --- | --- | --- | --- |
| Nucleation density | N₀ | How many seeds per cubic metre of liquid | 10¹⁵ m⁻³ (written as `Density: 1000` in ExaCA) |
| Mean nucleation undercooling | ΔT\_N | How cold the liquid must get, on average, before a seed fires | 5 K |
| Spread of that trigger | ΔT\_σ | How much the trigger varies from seed to seed | 0.5 K |

**The starting solid: the substrate.** Before anything melts, the metal plate underneath already has grains. ExaCA fills the plate with randomly placed, randomly oriented grains of a chosen average size, the **baseplate grain size**. We used 8.3 µm, the value from Kanak et al. (who took it from Knapp et al. 2023).

**What ExaCA needs as input.**

1. A **temperature history**: for every cell, when it melted, when it started to freeze, and how fast it was cooling. This comes from a separate heat or fluid-flow model (in my thesis, normally from the CFD model my partner runs).
2. The **material file** (the growth law above).
3. The **settings**: cell size, time step, nucleation numbers, substrate grain size, random seed.

**What ExaCA gives as output.** For every cell: which grain it belongs to (**GrainID**), whether it melted (**LayerID**: −1 means it never melted), and the angle between the grain's nearest ⟨100⟩ direction and the vertical (**misorientation**). These are saved as `.vtk` files that can be opened in ParaView or read with Python.

**What ExaCA does not do.** It does not calculate temperature or fluid flow; it only receives them. It does not model the fine branches inside a grain, only the grain as a whole. And it does not model dendrite branches breaking off in a stirred melt pool (**fragmentation**).

## Part 3 – What “validation” means, and why a model must be validated

**A computer model is a guess machine until it is tested.** ExaCA will always produce a colourful grain picture, even if it is installed wrongly, set up wrongly, or simply wrong about the physics. A nice-looking picture proves nothing. Before a thesis or a journal can use its answers, someone has to show, with numbers, that the answers are right.

**Two different questions, with two different names.**

| Question | Name | Everyday example | In this work |
| --- | --- | --- | --- |
| Does the program do what its own equations say? | **Verification** | Checking a calculator: does 2 + 2 give 4? | Stages 1 and 2 |
| Do those equations describe the real world? | **Validation** | Checking a weather forecast against tomorrow's actual weather | Stage 3 |

Verification checks the program against itself and against theory. Validation checks it against real measurements. Both are needed: a perfectly working program can still describe the world badly, and a good description is useless if the program has bugs.

**Pass rules are written before looking at the answer.** Every test in this work has a pass rule that was written into the script before the run, for example “the growth speed must be within −5% to +10% of the exact value”. This matters because it is very easy, without noticing, to decide afterwards that whatever came out is “close enough”. Fixing the rule first keeps the test honest.

**Noise and repeated runs.** ExaCA uses random numbers (for where seeds sit and which way grains point). Two runs that differ only in the random starting number (the **seed**) give slightly different grain pictures, just as two real metal samples are never identical. So a single difference between two runs means nothing unless it is bigger than this natural scatter. Several tests below measure that scatter first and then judge the result against it.

**Isolating the model.** If ExaCA is checked using temperatures from a complicated fluid-flow (CFD) model, and the grains come out wrong, nobody can tell whether ExaCA or the CFD model is to blame. So in every stage here, the temperature history is something simple and known exactly: either set by hand (Stages 1 and 2) or calculated from a textbook formula tuned to a measured melt pool (Stage 3). Any error that remains then belongs to ExaCA alone. This is why the ExaCA validation is done separately from my partner's CFD work.

## Part 4 – The plan, and why it is built this way

**The plan is a ladder: each step only makes sense if the step below it passed.** There is no point comparing ExaCA with real metal if the program is installed wrongly, and no point comparing it with theory if its growth speed is wrong.

1. **Stage 0 – Laptop check.** Is the right version installed, with parallel processing switched on?
2. **Stage 1 – Code checks (verification).**
   - 1a: does my installation reproduce the developers' own published example?
   - 1b: is the time step small enough, and how much do answers scatter between random seeds?
   - 1c: does a growing front move at exactly the speed the growth law gives?
3. **Stage 2 – Theory check (verification).** Does the switch from columnar to round grains happen where the classic Hunt–Gäumann theory says it should?
4. **Stage 3 – Real-metal check (validation).** Does ExaCA match NIST's measured grains from a real laser experiment?
   - 3b: repeat Kanak et al.'s published comparison.
   - 3a: compare grain by grain, with statistics, against NIST's raw microscope data.

**Why Kanak et al.** My supervisor's colleague, Sourav Saha, worked with Kanak and advised following Kanak's paper and using his model settings. Kanak et al. (International Communications in Heat and Mass Transfer, 2026) used ExaCA on the same NIST experiment, so repeating his result shows that I use ExaCA the same way a published, peer-reviewed study did. Reading the papers later showed that Kanak's settings come, unchanged, from an earlier paper by the ExaCA developers themselves (Knapp et al. 2023), which makes them even more trustworthy.

**Why NIST AM-Bench.** NIST ran a carefully controlled experiment called **AM-Bench 2018** specifically so that people could test their models. Everything is measured and published: the laser power, speed and spot size, the size of the melt pools, and microscope pictures of the grains. It is the standard public test case for this kind of model, and it is free.

**Why the material is IN625, not the thesis material.** The NIST experiment uses **IN625**, a nickel-based alloy (often called Inconel 625). Kanak used it too, and ExaCA already ships with a tested growth law for it. Testing ExaCA on a well-documented material first is standard practice: if it works where the answer is known, it can be trusted on a new case.

**Why IN625 and not a more popular metal?** Other metals, like IN718, stainless steel 316L or aluminium 6061, appear in more papers. But a fair test needs four things for the *same* laser line: the exact machine settings, the measured size of the melted groove, a grain photo (EBSD map) of that groove, and a growth law plus ExaCA settings that someone already published. Think of it like checking a calculator: you need a question whose answer is already printed in the back of the book. IN625 is the only metal where all four are printed.

| Metal | Growth law shipped with ExaCA | Public grain photo of single laser lines | Published ExaCA settings | Freezes into one kind of crystal only |
| --- | --- | --- | --- | --- |
| IN625 | yes | yes (NIST AMB2018-02) | yes (Knapp et al., 2023) | yes |
| 316L stainless | yes | not that we know of | no | not always |
| IN718 | no | maybe (NIST AM-Bench 2022) | no | yes |
| Al6061 | no | no | no | yes, but it cracks easily |

Why each column matters:

- **Growth law.** Without a ready one, we would have to work it out ourselves. If ExaCA then got the grains wrong, we could not tell whether ExaCA or our growth law was to blame.
- **Grain photo of the same line.** Lots of papers show grains, but rarely together with the exact settings and groove size of that same line.
- **Published settings.** With settings from someone else's paper, nothing is adjusted to make ExaCA look good. Choosing our own would be like marking our own exam.
- **One kind of crystal.** Some steels freeze as one crystal type and then change into another while cooling. The photo then shows the changed grains, not the ones ExaCA grew. IN625 stays the same crystal type all the way down to room temperature.

The thesis material does not need its own test of this kind. ExaCA's rules for how grains grow, compete and start are the same for every metal. The metal only changes three numbers: the growth law, the number of seeds and how cold the liquid must get before a seed starts. So ExaCA is tested where the answer is known, then used on the thesis metal with that metal's own three numbers.

**Why ExaCA is tested separately from the CFD model.** As explained in Part 3, this keeps any error clearly ExaCA's. The CFD model is validated separately, against its own reference paper.

**Why add Stage 3a when 3b already repeats Kanak.** Kanak compared one curve with one curve. As explained in Part 10 (Stage 3b), that particular curve looks almost the same for any random set of grains, so it cannot tell a good model from a poor one. Q1-journal reviewers now expect numbers, not just pictures, and the ExaCA developers' own 2026 paper asks for exactly this. Stage 3a provides it.

## Part 5 – Tools and setup

**Everything runs on my own laptop.** An Acer laptop with 12 processor threads, running Linux inside Windows through **WSL** (Windows Subsystem for Linux), which gives Linux about 7 GB of memory. No supercomputer was needed for validation: the biggest run took about 15 minutes.

**ExaCA installation.** ExaCA is written in C++ and uses a library called **Kokkos** so that one code can use many processor cores at once (through OpenMP). Where things live on the laptop:

| Folder | What is in it |
| --- | --- |
| `~/waam_ExaCA` | ExaCA source code; the build is in `~/waam_ExaCA/build` |
| `~/exaca-install` | The installed, fast (Release) ExaCA program and its material files |
| `~/exaca-install-unoptimised` | Backup of the old slow build |
| `~/exaca-validation/kit` | The validation scripts (the “kit”) |
| `~/exaca-validation/01-reference`, `01-kinetics`, `02-cet`, `03-ambench` | Results of each stage |
| `~/exaca-validation/figures` | The thesis figures |

**The slow-build discovery.** Early on, ExaCA runs were much slower than expected (Stage 1c took 15 minutes). The cause: ExaCA's build settings do not choose a build type by default, so it had been compiled without the compiler's speed optimisations, like a car stuck in first gear. Rebuilding with `-DCMAKE_BUILD_TYPE=Release` made a test run go from 56 seconds to 8 seconds, about 7 times faster, with identical answers. All of Stage 1 was then re-run on the fast build. Any timings in older notes were measured on the slow build.

**The kit: one script per stage.** Every stage is one short command. Each script runs ExaCA, analyses the output, and prints a verdict using pass rules fixed in advance. Shared settings live in `common.sh`.

| Script | What it does | Laptop time |
| --- | --- | --- |
| `0_check_env.sh` | Checks the installation, version, parallel mode and Python libraries | 10 s |
| `1a_reference.sh` | Runs the developers' example and compares it with their published files | 2 min |
| `1b_convergence.sh` | Runs one case with half the time step and with other random seeds | 7 min |
| `1c_kinetics.sh` | Measures the growth speed of a flat front at three speeds | 1.5 min |
| `2_cet_sweep.sh A` / `B` / `compare` | Runs the columnar-to-equiaxed sweep and compares it with theory | about 5 min each |
| `3a_caseB.sh` | NIST Case B: reads the EBSD map, tunes the heat source, runs ExaCA at two cell sizes, compares statistically | about 17 min |
| `3b_caseA.sh` | NIST Case A: Kanak's setup, texture and his Fig. 3f curve | about 3 min |
| `4_figures.sh` | Makes the thesis figures from the results | about 1 min |

The analysis is done in Python by two helper programs: `exaca_val.py` (comparisons, theory curves, EBSD reading, statistics) and `thermal_field.py` (the analytical heat source for Stage 3). `figures.py` draws the figures. The Python libraries used are NumPy, SciPy and Matplotlib.

**A record of everything.** The step-by-step runbook (“ExaCA Model Validation – Step-by-Step Runbook”) has the exact commands and every result, and this document explains them.

## Part 6 – Stage 0 and Stage 1: is the program working correctly?

### Stage 0 – Laptop check

**What:** the script `0_check_env.sh` checks that the ExaCA program found first on the computer is the right one, that it was built with parallel processing (OpenMP), that it is the expected code version (143c9b6), that its material files are installed, and that Python has NumPy, SciPy and Matplotlib.

**Why:** early on, an old single-core copy of ExaCA was being picked up instead of the new one, which made runs slow and confusing. Stage 0 catches that kind of mix-up in 10 seconds.

**Result:** passed (after installing SciPy, which was missing).

### Stage 1a – Can my copy reproduce the developers' own example?

**What:** ExaCA's developers publish a small test problem (a block of metal freezing upward from a flat base, “TestProblemDirS”) together with their own result files. I ran the same problem on my laptop and counted the grains in two slices through the block: a flat slice near the top (XY, at height 198 cells) and an upright slice (XZ, at position 100).

**Why:** if my installation (compiler, libraries, laptop) changed the answers, everything after this would be built on sand. Matching the developers' own output shows the installation behaves like theirs.

**Pass rule:** the grain count and mean grain area must agree within 1.5 times the natural counting noise. (When you count N random things, the count naturally wobbles by about √N; for 30 grains that is about 5.5.)

| Slice | Developers' grains | My grains | Difference | Allowed (1.5 × √N) | Result |
| --- | --- | --- | --- | --- | --- |
| XY, top | 30 | 35 | +5 (+16.7%) | ±8 | pass |
| XZ, side | 186 | 199 | +13 (+7.0%) | ±20 | pass |

**Meaning:** the percentages look large only because the numbers are small; in counting-noise terms both differences are normal. My installation behaves like the developers' own.

### Stage 1b – Is the time step small enough? How noisy is one run?

**What:** ExaCA moves forward in small time steps, like frames of a film. If the steps are too big, fast events are skipped and the answer depends on the step size, which would be a numerical error. I ran one realistic test case (a 25 µm-cell slab with nucleation switched on) four times: with a 2 µs step, with a 1 µs step, and twice more with the 2 µs step but different random seeds.

**Why:** the first comparison (2 µs vs 1 µs) shows whether the step is small enough. The seed runs show how much the answer moves for purely random reasons, which tells us how big a difference has to be before it means something.

**Pass rule:** halving the step must change grain count and mean grain volume by less than 5%.

| Comparison | Grain count | Mean grain volume | Nucleated fraction |
| --- | --- | --- | --- |
| 2 µs step | 4675 | reference | 0.352 |
| 1 µs step | 4678 (+0.06%) | −0.1% | 0.357 |
| Other random seeds (2 µs) | — | — | 0.227 and 0.267 |

**Meaning:** halving the step changed almost nothing (0.1%), so the step is small enough. Changing only the random seed moved the fraction of newly started grains by up to 0.125, which is 27 times more than halving the step did (0.005). So random scatter, not the time step, is the main source of run-to-run difference, and later comparisons must be judged against that scatter. (This test used an aluminium-alloy material file left over from early work; it is a test of the numerics only, so the material does not matter here.)

### Stage 1c – Does the front grow at the speed the growth law says?

**What:** I set up the simplest possible freezing: a flat front moving straight up at a fixed speed V, through a fixed temperature gradient (G = 5 × 10⁵ K/m), with no new grains allowed. At steady state, the front must sit at exactly the undercooling that the growth law (the IRF) gives for that speed. I ran three speeds, 0.06, 0.2 and 0.6 m/s, and read ExaCA's measured front undercooling.

**Why:** the growth law is the heart of ExaCA. If the front does not move at the right speed, nothing else can be right. This test checks it against an exact answer, with no randomness involved.

**Pass rule:** within −5% to +10% of the exact value (a little lag behind the exact value is expected from the grid).

| Speed V | Exact undercooling from the IRF | ExaCA's error | Result |
| --- | --- | --- | --- |
| 0.06 m/s | 15.62 K | +1.7% | pass |
| 0.2 m/s | 34.75 K | +1.0% | pass |
| 0.6 m/s | 67.63 K | −0.1% | pass |

**Meaning:** ExaCA grows grains at the speed its material law says, within 2%, over a tenfold range of speeds. Two small bugs in ExaCA's output were found and worked around here (see Part 13).

## Part 7 – Stage 2: does ExaCA follow the classic theory of columns versus round grains?

**The question.** Part 1 explained that freezing metal makes either long columns or round grains. Whether new round grains can form depends on a race. The growing columns push forward into the liquid. Just ahead of them is a thin layer of liquid that is colder than its freezing point. If that cold layer is thick enough, new grains have room to start there before the columns arrive, and the structure turns round (equiaxed). If it is thin, the columns arrive first and swallow every new seed, and the structure stays columnar.

**What controls the thickness of that cold layer.** The **thermal gradient G**: how fast temperature changes with distance, in kelvin per metre. A steep gradient (large G) means the temperature climbs quickly above freezing just ahead of the front, so the cold layer is thin and columns win. A gentle gradient (small G) gives a thick cold layer and round grains. So, as G goes up, the structure switches from round to columnar. That switch is the **CET**.

**The theory.** Hunt (1984), refined by Gäumann and co-workers, gave a formula for the fraction of round (equiaxed) grains, φ, from the gradient G, the number of seeds N₀, the seed trigger undercooling ΔT\_N, and the undercooling at the column tip ΔT\_c (which comes from the growth law at the front speed):

```latex
\phi = 1 - \exp\left[-\frac{4\pi N_0}{3}\left(\frac{\Delta T_c}{(n+1)\,G}\right)^{3}\left(1 - \left(\frac{\Delta T_N}{\Delta T_c}\right)^{n+1}\right)^{3}\right]
```

Here n describes how steeply the growth law rises (n = 1.593 for IN625 at 0.2 m/s), and ΔT\_c = 34.75 K at 0.2 m/s. Hunt's own rule of thumb: the structure is fully round when φ > 0.49 and fully columnar when φ < 0.0066.

**A neat prediction to test.** The formula says the switch point moves with the cube root of the seed density: G\_switch ∝ N₀^(1/3). So if the seed density is cut by a factor of 8, the switch should move to a gradient exactly 2 times smaller (because 8^(1/3) = 2). This is a sharp test that does not depend on any tuning.

**What was run.** A block of liquid IN625 (100 × 100 × 300 cells, 1 µm each) freezing upward at 0.2 m/s, with the gradient G set by hand. Two sweeps:

- **Sweep A:** seed density N₀ = 10¹⁵ m⁻³ (the value Kanak used); G = 0.5, 1, 2, 4, 8 and 16 million K/m; three random seeds at each G.
- **Sweep B:** N₀ = 1.25 × 10¹⁴ m⁻³ (8 times fewer seeds); G from 0.25 to 8 million K/m.

**How round grains were counted.** Each grain in the upper half of the block was measured: if it is less than twice as tall as it is wide (aspect ratio < 2), it counts as round. A simpler idea (counting how many grains started fresh in the liquid) turned out to be wrong: some fresh grains happen to point their fast direction straight up, catch up with the front, and grow as columns. The first version of the test used the simple count and put the switch 2.5 times off; changing to the shape count fixed it.

**Pass rules (fixed in advance).** Test A: ExaCA's switch point (where φ = 0.5) must be within a factor of 2 of the theory. Test B: the shift between the two sweeps must be within ±25% of the predicted factor of 2.

**Results.**

| G (million K/m) | Theory, A | ExaCA, A (mean ± spread of 3 seeds) | Theory, B | ExaCA, B |
| --- | --- | --- | --- | --- |
| 0.25 | — | — | 1.00 | 0.975 |
| 0.5 | 1.00 | 0.985 ± 0.002 | 1.00 | 0.957 |
| 1 | 1.00 | 0.954 ± 0.004 | 0.709 | 0.770 |
| 2 | 0.709 | 0.755 ± 0.007 | 0.143 | 0.174 |
| 4 | 0.143 | 0.124 ± 0.007 | 0.019 | 0.013 |
| 8 | 0.019 | 0.006 ± 0.001 | 0.002 | 0.001 |
| 16 | 0.002 | 0.001 | — | — |

| Check | Theory | ExaCA | Off by | Rule | Result |
| --- | --- | --- | --- | --- | --- |
| Switch point, sweep A | 2.43 million K/m | 2.65 million K/m | 1.09× | within 2× | pass |
| Switch point, sweep B | 1.21 million K/m | 1.37 million K/m | 1.13× | within 2× | pass |
| Shift when seeds cut 8× | 2.00 | 1.93 | −3.5% | within ±25% | pass |

**Meaning.** ExaCA's switch from round to columnar grains lands within 9–13% of the classic theory, and when the seed density changes it moves by almost exactly the predicted amount. The small, consistent offset (ExaCA switches at a slightly higher gradient than theory) is the same in both sweeps and much bigger than the seed-to-seed scatter, so it is a real, systematic difference, not noise. It is expected, because the theory is itself a simplification (it treats the column front as flat and the seeds as points). The ExaCA developers did a similar check in 2021 (Rolchigo, Plotkowski and Belak); this result agrees with theirs. Figure 1 below shows the two sweeps against the theory curves.

&#91;image: Figure 1: equiaxed fraction against thermal gradient, ExaCA and Hunt–Gäumann theory\]

*Figure 1 – Columns versus round grains at 0.2 m/s. Lines: Hunt–Gäumann theory; circles: ExaCA (sweep A averaged over three seeds). Blue: N₀ = 10¹⁵ m⁻³; red: 8 times fewer seeds. Dotted lines: Hunt's fully-columnar and fully-round limits. How to read it: on the left (gentle gradient) almost everything is round; on the right (steep gradient) everything is columnar; ExaCA's circles follow the theory curves, and cutting the seeds 8-fold moves the switch left by the predicted factor of 2.*

## Part 8 – Stage 3 background: the real experiment and how it was copied in the computer

### The NIST experiment (AM-Bench 2018, test AMB2018-02)

**What NIST did.** NIST took flat plates of IN625 (24 × 25 mm, 3.2 mm thick) and swept a laser across them in straight lines, 14 mm long, with no metal powder on top (“bare plate”). Each line melted a thin groove of metal that froze again right behind the laser. Then they cut the plates across the lines, polished the cut faces, and photographed the grains inside the frozen grooves. Because nothing else was added, these single lines are the simplest possible real test of a grain model.

**Three settings (cases).** On NIST's own research laser, the **AMMT** (the machine that made the tracks NIST later cut up and photographed):

| Case | Laser power (true, measured) | Speed | Measured pool width | Measured pool depth | Measured pool length |
| --- | --- | --- | --- | --- | --- |
| A | 137.9 W | 400 mm/s (0.4 m/s) | 148 ± 1 µm | 42 ± 0.5 µm | 300 µm |
| B | 179.2 W | 800 mm/s | 123 ± 2 µm | 36 ± 0.6 µm | 359 µm |
| C | 179.2 W | 1200 mm/s | 106 µm | 30 µm | 370 µm |

The programmed powers were 150 W (A) and 195 W (B, C); the true powers were measured later and are lower. The pool sizes come from Lane et al. (2020), Table 4. Case C was not used here.

**The laser spot size.** The laser beam is brightest in the middle and fades towards its edge (a **Gaussian** beam). NIST first quoted the AMMT spot as 100 µm across, then corrected it to a **D4σ** diameter of 170 µm. For a Gaussian beam, D4σ equals the diameter where brightness has fallen to 1/e² (about 13.5%) of the centre, so the corrected **beam radius** is 85 µm. Kanak et al. used 50 µm, which is the spot of NIST's other (commercial) machine. In this work the radius is tuned to the measured pool anyway (below), so this difference does not affect the results.

**What the grains looked like.** Stoudt et al. (2020) cut and imaged tracks 5 (Case A), 10 (Case B) and 3 (Case C) with **EBSD** (a microscope technique that measures every grain's orientation, explained in Part 9). They found long columnar grains that grew from the edges of the pool towards its centre, continuing the plate's own grains (epitaxial growth), and **no preferred orientation** (random texture). Levine et al. (2020) explain that NIST judged the modelling challenge on these tracks only by eye, because no quantitative measures were available.

**What NIST data could actually be downloaded.** The raw EBSD maps of tracks 5 and 10 are listed on NIST's results page, but the download links are broken (“HTTP 500” error). I emailed NIST; Dr Lyle Levine replied that the problem is known and passed the request to Maureen Williams, who has the data. Meanwhile, NIST's description page offers one free **example EBSD map of a Case B track** (taken in 2017), with NIST's own melt-pool outline drawn on it. That example map is the real-metal target for Stage 3a.

**Other measured facts used.**

- The plate's material certificate gives the alloy composition and an ASTM grain size of 8 (an average grain crossing length of about 22.5 µm in the plate as delivered).
- IN625 heat properties from Gan et al. (2019), Table 1: density 8440 kg/m³, melting range 1563 K (solidus, fully solid) to 1623 K (liquidus, fully liquid), heat conductivity 30.06 W/(m·K) and specific heat 720 J/(kg·K) at the solidus.

### Making the temperature history: an analytical heat source

**The need.** ExaCA needs to know, for every cell, when it melted, when it started to freeze, and how fast it cooled. Kanak got this from a full CFD simulation. Here it comes from a classic formula instead, so that ExaCA is tested on its own (Part 3).

**The formula.** For a heat source moving steadily across a thick plate, the temperature everywhere around it can be written down with a known formula. The simplest version (Rosenthal, 1946) treats the laser as a point. The version used here (**Eagar–Tsai**, 1983) spreads the heat over a Gaussian spot like a real beam. It only includes heat conduction: no flowing liquid and no latent heat (the heat released when metal freezes). The program `thermal_field.py` computes it, and its built-in self-test checks it against the Rosenthal formula and a fine scan.

**Tuning it to the real pool (calibration).** Two numbers in the formula are not known exactly: the **absorptivity** η (the fraction of laser power the metal actually absorbs; the rest reflects away) and the effective beam radius. The program adjusts both, step by step, until the model's pool has the measured width and depth.

| Case | Target pool (Lane 2020) | Fitted absorptivity | Fitted beam radius | Model pool | Model length (liquid) |
| --- | --- | --- | --- | --- | --- |
| A | 148 × 42 µm | 0.374 | 80.2 µm (true 85) | 148.0 × 42.0 µm | 235 µm |
| B | 123 × 36 µm | 0.352 | 62.7 µm (true 85) | 124.0 × 36.0 µm | 264 µm |

**A check of the heat source itself.** With NIST's true power and true 85 µm spot, and only the absorptivity tuned to the width, the formula predicts the depth 7% too shallow for Case A but 33% too shallow for Case B. So for Case B an effectively smaller spot is needed. This is a known limit of conduction-only models: Robichaud et al. (2019), using full fluid-flow CFD, also predicted Case B too shallow (30.7 against 36 µm), and Kollmannsberger et al. (2019) reached about 7% with a conduction model. Fitting both numbers to the measured pool is the standard fix, and it makes the pool size right by construction. The modelled pool lengths (235 and 264 µm) are shorter than NIST's (300 and 359 µm), partly because NIST measured length to the solidus (fully solid) and the model reports it to the liquidus.

**Writing it for ExaCA.** For every cell of the ExaCA grid inside the melted region, the program writes: when the liquid front arrived (melting time), when the temperature dropped back through the liquidus (start of freezing), and the cooling rate at that moment. It also keeps a 15 µm border of never-melted plate around the pool. That border matters: without it, ExaCA's simulated region would end exactly at the pool edge, and one could not see which grains continue from the plate.

**Cell sizes and time steps.** Runs used 1.25 µm cells (Kanak's value) and 0.625 µm cells (to check that the answer does not depend on the grid). The time step was chosen so that the front moves at most 2% of a cell per step and the temperature drops at most 0.1 K per step (about 0.017–0.033 µs).

## Part 9 – Stage 3a: ExaCA against NIST's real grain map, number by number

**Result first:** for NIST Case B, ExaCA gets the number of grains, their size, how many grew from the plate, and their (random) orientation right; it gets their elongation and lean wrong. 4 of 7 tests pass at both cell sizes.

### What an EBSD map is

**EBSD (electron backscatter diffraction)** is a microscope method. An electron beam is pointed at one tiny spot of the polished metal. The atoms there scatter the electrons into a pattern of lines (like a fingerprint) that tells exactly which way that spot's crystal is turned. The beam then steps to the next spot, and the next, in a grid. The result is a map where every point has a measured orientation. NIST's example map has 1218 × 890 points spaced 0.14 µm apart, covering 170 × 125 µm; the metal fills the top 54 µm (the rest of the scan is empty background).

**Turning points into grains.** Neighbouring points whose orientations differ by less than 5° are counted as the same grain. This is the usual rule in EBSD work. Tiny “grains” smaller than 25 µm² are ignored, both in the EBSD and in ExaCA, because ExaCA's cells are too coarse to show anything that small. That way both are compared at the same level of detail.

**Where the melt pool is.** EBSD alone cannot show where the pool ended, because grains continue straight across the boundary from the plate. NIST drew the boundary by hand on their Figure 8. The kit places that line onto the map's own grid by matching the figure's colours to NIST's map image (a match score of 0.93 out of 1) and stores it in `AMB2018-02_CaseB_boundary.csv`. The plate surface is found from the map's flat edges outside the pool.

### What was measured on the real map

| Quantity | Value | Plain meaning |
| --- | --- | --- |
| Pool width at the plate surface | 136.3 µm | This 2017 example track is about 10% wider than NIST's measured Case B average (123 µm) |
| Pool depth below the plate | 35.5 µm | Matches NIST's Case B average (36 µm) |
| Raised bead above the plate | 4.4 µm | Left out of the comparison, because the heat model has a flat top |
| Grains in the pool section | 40 | Counted with the 5° and 25 µm² rules |
| Pool area in the section | 3540 µm² | Below the plate surface only |
| Plate grain size, all boundaries | 4.6 µm average crossing length | Counting twin boundaries (see below) |
| Plate grain size, twins ignored | 13.5 µm | The convention of the ASTM standard |
| Twin boundaries inside the pool | 24% of boundary length | Inherited from the plate |

**Twins.** IN625 plates contain many **annealing twins**: thin bands inside a grain whose crystal is flipped by exactly 60° about a particular axis. They count as separate orientations when grains grow on top of them. Counting them as boundaries, the plate's grains match an ExaCA baseplate grain size of about 6.7 µm; ignoring them, about 19.6 µm. Kanak's 8.3 µm sits close to the first, so it was kept. (ExaCA places plate grains at random, and for such random grains the average crossing length is 0.687 times the grain spacing; that factor converts the measured length into ExaCA's setting.)

### The six things compared, in plain words

| Measure | What it means |
| --- | --- |
| Grain number density | How many grains per 1000 µm² of pool cross-section |
| Mean grain area | The average size of a grain in the cross-section |
| Area rooted in the base metal | Share of the pool covered by grains that continue from the plate in the same slice |
| Equiaxed area fraction | Share of the pool covered by round-ish grains (less than 2 times longer than wide) |
| Median aspect ratio | How elongated a typical grain is (length ÷ width) |
| Median tilt from vertical | How far a typical grain's long axis leans from straight up, in degrees |

Plus the **texture curve (MRD)**: for each grain, the angle between its nearest fast-growth direction and straight up, counted and divided by what perfectly random grains would give. A value of 1 means “as common as random”; 2 means twice as common.

### How the comparison is judged

**The problem with comparing one picture.** The EBSD map is one slice with only 40 grains. A different slice of the same track would give somewhat different numbers just by chance. So comparing it with ExaCA's average would be unfair.

**The fair test.** ExaCA's track is cut into 25 cross-sections, one every 10 µm along the steady middle part (30% to 80% of its length). Each slice is measured exactly like the EBSD. This shows how much a single slice naturally varies. Then the rule (fixed in advance) is: **a measure passes if the real EBSD value falls inside the range covered by the middle 90% of ExaCA's slices** (the 5th to 95th percentile). For texture, at least 80% of the angle bins must fall inside that range.

### Results (laptop, 10 December 2026)

| Measure | EBSD (real) | ExaCA, 1.25 µm cells: mean \[5–95% range\] | ExaCA, 0.625 µm cells |
| --- | --- | --- | --- |
| Grains per 1000 µm² | 11.3 | 10.8 \[9.2–12.4\] pass | 10.3 \[8.8–11.4\] pass |
| Mean grain area | 77 µm² | 83 \[72–95\] pass | 88 \[78–102\] just outside |
| Area rooted in base metal | 0.49 | 0.44 \[0.33–0.56\] pass | 0.51 \[0.42–0.59\] pass |
| Equiaxed area fraction | 0.21 | 0.33 \[0.25–0.45\] fail | 0.29 \[0.17–0.41\] pass |
| Median aspect ratio | 2.94 | 2.38 \[2.08–2.68\] fail | 2.46 \[2.12–2.75\] fail |
| Median tilt from vertical | 36° | 53° \[47–59°\] fail | 50° \[42–57°\] fail |
| Texture bins inside range | — | 12 of 12 pass | 12 of 12 pass |

**Meaning, line by line.**

- **Grain count and size agree** within 5–9% and 7–13%. At the finer grid, the mean area misses the range by 1%; in practice that is agreement.
- **Growth from the plate agrees**: about half of the pool is covered by grains that visibly continue from the plate, in both.
- **Texture agrees**: both are close to random, as NIST reported.
- **Shape does not agree**: real grains are about 20% more elongated (2.94 against 2.38–2.46) and stand about 15° more upright (36° against 50–53°). In Figure 2 this is visible by eye: in the real map, tall thin grains fan straight up to the top centre; in ExaCA, grains in the middle are wider and lean sideways.
- **The finer grid moves the shape towards reality, but only slowly** (tilt 53° to 50°, aspect 2.38 to 2.46), while grain size grows slightly away from it. Part 11 explains why.

**Checks that rule out simple explanations.**

- *Is it the pool outline?* In an earlier run tuned to this map's own pool (136 × 36 µm), the simulated outline followed NIST's drawn line within 2–3 µm across the whole width, and the shape mismatch was the same.
- *Is it the comparison itself?* Re-measuring the EBSD map after coarsening it to ExaCA's grid gave the same numbers, so the different resolutions do not cause it.
- *Is it luck?* The mismatch is outside the range of 25 slices and appears at both cell sizes, so it is not chance.

Figure 2 shows the real and simulated cross-sections side by side; Figure 3 summarises all six measures.

&#91;image: Figure 2: NIST EBSD cross-section and ExaCA cross-section of Case B\]

*Figure 2 – (a) NIST's real Case B track, measured by EBSD, with NIST's drawn pool boundary. (b) ExaCA's cross-section at 1.25 µm cells. Colours show which crystal direction points straight up (key on the right: red = a cube edge points up, green = a cube face diagonal, blue = a cube corner); pale areas are the plate that never melted. How to read it: grain sizes look alike, and grains continue from the plate in both; but in (a) tall thin grains fan straight up to the top centre, while in (b) the middle grains are wider and lean sideways. The simulated pool is narrower because it uses NIST's average Case B width (123 µm), while this example track is 136 µm wide.*

&#91;image: Figure 3: Stage 3a summary, each measure as ExaCA divided by EBSD\]

*Figure 3 – Every Stage 3a measure as ExaCA's value divided by the EBSD value. The orange line at 1.0 is the real metal. Bars: the range of ExaCA's middle 90% of slices; dots: their average; dark = 1.25 µm cells, light = 0.625 µm. A filled dot means the real value lies inside ExaCA's range (pass); an open dot means outside (fail). How to read it: the top three rows sit on the line (count, size, growth from the plate); the bottom two (elongation and tilt) miss it at both cell sizes.*

## Part 10 – Stage 3b: repeating Kanak et al.'s validation

**Result first:** with Kanak's settings on NIST Case A, my ExaCA run gives his key curve with a peak of 2.19 at 43.8°, against his 2.40 at 42.5°. His result is reproduced.

### What Kanak et al. did

Kanak et al. (International Communications in Heat and Mass Transfer, volume 179, article 112194, 2026; also on arXiv as 2511.15725) built a CFD model of laser melting, fed its temperatures to ExaCA, and checked ExaCA against the NIST single tracks in their Figure 3:

- **Fig. 3e** puts their simulated grain map next to a NIST grain picture.
- **Fig. 3f** compares two curves: their model's curve peaks at 2.40 at 42.5°; the experimental curve peaks at 2.38 at 45.5°.

Their ExaCA settings (Table 1): 1.25 µm cells, the stock IN625 growth law, 8.3 µm baseplate grains, N₀ = 10¹⁵ m⁻³, ΔT\_N = 5 K, ΔT\_σ = 0.5 K. These are exactly the settings of Knapp et al. (2023), a paper by the ExaCA developers on the same NIST tracks.

### What their Figure 3f curve actually measures

Reading the paper closely showed that Fig. 3f is not the texture curve used in Stage 3a. It is a **grain-boundary misorientation distribution**: for every pair of neighbouring grains, the angle you would have to turn one grain's crystal to line it up with the other's; then the share of boundaries at each angle, divided by a flat (uniform) share.

**A surprise about random grains.** If you take cubes and turn each one completely at random, then measure the turn angle between neighbours, the angles are *not* spread evenly. Angles around 45° are the most common, simply because there are many more ways to be turned by 45° than by 5°. (Mathematician J. K. Mackenzie worked out this curve in 1958.) On Kanak's scale (divided by flat), perfectly random grains peak at **2.42 at 45.5°**. Kanak's experimental curve peaks at 2.38 at 45.5°: practically the random curve.

**What that means.** The agreement in Fig. 3f shows that both the model and the experiment are close to random, which NIST itself reported. It is a correct result, but it is not a demanding test: almost any model that produces random grains would pass it. That is the reason Stage 3a was added.

### What was run

The script `3b_caseA.sh` tunes the heat source to NIST's Case A pool (148 × 42 µm; result: absorptivity 0.374, beam radius 80.2 µm, both pool errors 0.0%), writes the temperature history on the 1.25 µm grid, runs ExaCA with Kanak's settings (169 s on the laptop), and computes two curves over the steady middle of the track.

### Results

| Quantity | Kanak et al. | This work | Random grains on the same scale |
| --- | --- | --- | --- |
| Fig. 3f curve peak (÷ uniform) | 2.40 at 42.5° (model); 2.38 at 45.5° (experiment) | 2.19 at 43.8° | 2.36 at 46.2° |
| Pool texture, MRD (⟨100⟩ to vertical) | — | between 0.6 and 1.22 at all angles; peak 1.22 at 47° | 1 everywhere |
| Share of newly started (nucleated) grains | — | 2.6% | — |

**Meaning.**

- **Kanak's result is reproduced.** The peak position matches within about 1–2°, and the height within 9%. The remaining gap most likely comes from the different temperature fields (his CFD against my analytical heat source) and from random seeds.
- **The texture is random**, as NIST found: every angle appears about as often as for random grains. The low first point (0.6 at 0–5°) covers a tiny range of directions, so it holds few grains and is the noisiest; the bump at 47° (1.22) is small compared with real textures in printed metal (values of 2 to 5 or more).
- **Almost all grains grew from the plate.** Only 2.6% started fresh in the liquid, matching NIST's observation of epitaxial growth.

Figure 4 shows the reproduced curve with Kanak's two peaks and the random-grain curve.

&#91;image: Figure 4: grain-boundary misorientation distribution, this work against Kanak et al.\]

*Figure 4 – Kanak et al.'s Fig. 3f quantity, reproduced for Case A. Blue: this work (peak 2.19 at 43.8°); orange square and triangle: Kanak's model and experimental peaks; grey dashed: what perfectly random grains give. How to read it: all three sit on the random-grain curve, which is why this curve confirms random texture but cannot tell a good model from a poor one.*

### Points noted in Kanak's paper (raise politely, not as criticism)

- The experimental picture in Fig. 3e is NIST's example **Case B** map (the same map used in Stage 3a), while the simulation is labelled Case A.
- The real NIST map has many 60° twin boundaries (24% of boundary length in the pool). Kanak's experimental curve has no peak at 60°, so it must have been processed (perhaps twins removed). It is credited to Yuan et al. (2024), which should be checked.
- Table 1 says 1.25 µm cells, while the text says 2.5 µm; his GitHub repository uses different nucleation numbers (Density 50, mean undercooling 1 K). Table 1 also lists the growth-law constant D as −2.55 × 10⁻² (the aluminium 6061 value; the stock IN625 file has D = 0), and his cooling rate uses 600 °C as the solidus, which is the aluminium value.
- Kanak replied (11 December 2026) that he no longer has the input files or scripts; everything left is in his GitHub repository, and the IN625 growth law can be taken from ExaCA's own files or derived from first principles. So the reproduction uses his published Table 1. The repository's one ExaCA input file turned out to be for his aluminium alloy (Al6061) welding work, not for IN625, so Table 1 is the only IN625 setting on record. As an extra check, that file's settings (nucleation density 50 × 10¹² m⁻³, mean nucleation undercooling 1 K, plate grains 20 µm, 2.5 µm cells) were also run: the Fig. 3f peak became 2.57 at 43.8° on the laptop. His 2.40 lies between the two settings (2.19 and 2.57), and all stay close to the random-grain value of 2.36, so the conclusion does not depend on which settings he actually used.

## Part 11 – Why the grain shape does not match: the resolution limit

**Short answer:** under a laser, temperature changes so sharply that ExaCA's boxes are too big to tell which of two competing grains should win. Grain size does not depend on who wins; grain shape does. The ExaCA developers described this limit themselves in 2025.

**An everyday picture.** Imagine judging a 100 m race with a stopwatch that only ticks once every 10 seconds. Every runner finishes “at 10 seconds”, and you cannot tell who won. The race was real, but your measuring tool was too coarse. ExaCA's grid can be too coarse in the same way.

**What happens inside ExaCA.** Each cell has one temperature, the one at its centre. A growing grain uses that one value to decide how fast it grows. Under a laser the temperature can change by about 24 K across a single 1.25 µm cell (the gradient is about 1.9 × 10⁷ K/m in Case B). Now picture two grains racing side by side. The one whose fast direction points closer to the heat should win, because it needs a little less undercooling. But that difference is only a few kelvin, smaller than the jump from one cell to the next. The grid cannot “see” it, so the winner is decided partly by how the grains happen to sit on the grid, not by the physics.

**The developers' criterion.** Rolchigo et al. (2025, Computational Materials Science 249, 113648) turned this into a number, θ\_min: the smallest difference in direction between two grains that ExaCA is guaranteed to judge correctly.

```latex
\theta_{min} = \cos^{-1}\left[\left(\frac{d\,G\,\Delta x}{(V/a)^{1/b}} + 1\right)^{-b}\right]
```

Here G is the thermal gradient, Δx the cell size, V the speed of the freezing front, a = 0.00137 and b = 1.42 describe the IN625 growth law, and d (between 1 and 1.73) depends on how the gradient sits on the grid. They showed that if θ\_min is above about 25°, textures come out noticeably too weak; above 54.7° (the largest possible difference between cube directions), grain competition is decided by the grid alone.

**θ\_min for the NIST tracks** (calculated from the calibrated heat sources, along the back of the melt pool where grains grow):

| Cell size | 2.5 µm | 1.25 µm | 0.625 µm | 0.3125 µm |
| --- | --- | --- | --- | --- |
| Case A (G about 1.6 × 10⁷ K/m) | 78° | 69° | 56° | 44° |
| Case B (G about 1.9 × 10⁷ K/m) | 77° | 67° | 55° | 43° |

**What the table says.** At every cell size that a laptop (or even a normal computer cluster) can run, θ\_min is above or near 54.7°. So, by the developers' own measure, ExaCA cannot resolve grain competition for these laser tracks. Even a 0.3125 µm grid, eight times more cells than 0.625 µm, would still be around 43°.

**How this explains every Stage 3a result.**

- **Grain number and size are right**, because they are set mainly by the plate's grains growing straight on (epitaxy) and by the pool size, not by who wins a close race.
- **Elongation and tilt are wrong**, because they come from which grains win the race and keep growing.
- **The finer grid helps only a little** (tilt 53° to 50°), exactly as expected while θ\_min stays above 54.7°. The small change between 1.25 and 0.625 µm is not real convergence.
- **Kanak's and Knapp's comparisons did not catch it**, because they were judged by eye, and by eye the maps look alike: similar grain sizes, grains growing from the plate, random colours.

**The ExaCA developers say the same.** Rolchigo et al. (2024) found that ExaCA misses some grains that branch sideways in real metal, and wrote that the likely cause is the octahedron approximation and its handling of side branches. Rolchigo et al. (2025) suggest the fix: let each growing tip use the temperature at the tip itself, not at the cell centre (a 3D version of a method by Pineau et al.). That would mean changing ExaCA's code, which is outside the scope of this thesis. It is stated as a limitation instead.

## Part 12 – What earlier papers did, and where this work fits

**Short answer:** everyone before compared ExaCA with real metal mostly by eye; this work is the first to test it on the NIST single tracks with numbers and statistics, and that is how the grain-shape error was found.

| Paper | What they tested | How they compared | What it means for this work |
| --- | --- | --- | --- |
| Rolchigo, Plotkowski & Belak 2021 | Columns versus round grains, against theory | Analytical theory | Same idea as Stage 2; my result agrees |
| Rolchigo et al. 2022 (the ExaCA paper) | A multi-layer NIST part (AMB2018-01, thin leg) | By eye: grain maps and pole figures | First ExaCA validation |
| Rolchigo, Carson & Belak 2022 | How grain size depends on N₀ and plate grain size over many layers | Many runs (sensitivity) | Shows nucleation settings matter; no single tracks |
| Knapp et al. 2023 | **The same NIST single tracks (A, B, C)**, heat source tuned to Lane's pools | **By eye only** (“agree well”) | Source of Kanak's settings; the closest earlier work |
| Rolchigo et al. 2024 | Texture in a thick multi-layer NIST part | By eye | Names ExaCA's side-branching weakness |
| Rolchigo et al. 2025 (ExaCA v2.0) | Texture against cell size | By eye | Cell size changes texture strongly |
| Rolchigo et al. 2025 (numerical sensitivity) | Grain competition against cell size and gradient | Against a derived criterion | Gives θ\_min, used in Part 11 |
| Rolchigo et al. 2026 (model credibility) | 125 runs against one cross-section of a multi-layer part | % error in mean grain area and texture; called “qualitative agreement” | Asks for more measures, more sections, transverse (YZ) sections, better grain competition |
| Kanak et al. 2026 | NIST Case A with CFD + ExaCA | One curve (Fig. 3f) and one picture | Reproduced in Stage 3b |
| Robichaud et al. 2019 | A different grain model on the same tracks (2nd place in NIST's challenge) | By eye, against the same example map | Also under-predicted Case B depth |

**Where this work adds something new.**

1. **Quantitative single-track validation.** Grain count, size, elongation, tilt, equiaxed share, epitaxy and texture, each judged against ExaCA's own slice-to-slice scatter, on transverse (YZ) sections. Rolchigo et al. (2026) list exactly these (more measures, YZ sections) as future work.
2. **A failure that by-eye comparisons missed.** Grain size is right but shape is wrong, and it is shown with numbers.
3. **A diagnosis.** The developers' own θ\_min criterion, applied for the first time to a real benchmark and tied to a measured error.
4. **A clear reading of Kanak's Fig. 3f.** It is the random-grain curve, which is why it cannot discriminate between models.

## Part 13 – Problems met along the way, and how each was fixed

These are worth remembering: most of them would silently give wrong answers if repeated.

| Problem | What we saw | Cause | Fix |
| --- | --- | --- | --- |
| Wrong ExaCA program used | Runs slow, on one core | An old single-core copy was found first on the computer's search path | Renamed the old copy; set the search path in `~/.bashrc`; Stage 0 now checks it |
| Very slow runs | Stage 1c took 15 minutes | ExaCA has no default build type, so it was built without speed optimisation | Rebuilt with `-DCMAKE_BUILD_TYPE=Release`: 56 s became 8 s, same answers |
| “No such file” and input-reading errors | ExaCA stopped at start | Commands run from the wrong folder | Each script now moves into its own folder first |
| Analysis frozen for over 30 minutes | ExaCA's own grain-analysis tool never finished | Two of its shape calculations run on one core only | Wrote our own Python analysis instead |
| Crash when printing front undercooling | ExaCA stopped with a memory error | ExaCA bug: this output needs two other fields switched on too | Always request those two fields as well |
| “Initial undercooling” always zero | A column of zeros in the output | ExaCA bug: the value is stored as min(0, …) | Use the “final undercooling” column instead |
| CET first came out 2.5× off | Stage 2 failed its first try | Counted “newly started grains” instead of round grains; well-aligned new grains grow as columns | Count grains by shape (aspect ratio below 2) |
| Wrong metric in Stage 1a | Pole-figure correlation of only 0.29 | Random numbers differ between computers, so grain-by-grain matching is meaningless | Compare grain counts and areas within counting noise |
| Heat-source self-test failed | Front and back of the pool swapped | Bug in the test comparison | Fixed the comparison |
| Texture curve ended at 0 | Last point dropped to zero at 55° | The last angle bin was only 1° wide (54.7° is the maximum possible) | Merged it into a 6° bin (49.5–55.5°) |
| Python library missing | Stage 0 failed | SciPy not installed | `pip install scipy` |
| Missing grains at the pool edge | Grains from the plate looked cut off | ExaCA's region ended at the last melted cell | Added a 15 µm border of never-melted plate around the pool |
| Case B shape changed a lot with grid | Results differed between 2.5 and 1.25 µm | 2.5 µm cells are too coarse for a 36 µm-deep pool | Use 1.25 and 0.625 µm only |
| NIST downloads broken | “HTTP 500” on every EBSD link for tracks 5 and 10 | Problem on NIST's server | Emailed NIST (reply received); used NIST's example Case B map meanwhile |
| Pool boundary not in the data | EBSD shows grains, not the pool edge | NIST drew the edge only on a figure, which turned out to be a cropped copy of the map | Matched the figure to the map image by colour and copied the line onto the map's grid |
| Kanak's curve misread at first | Compared the wrong kind of curve | His Fig. 3f is a boundary-angle curve, not the ⟨100⟩ texture curve | Added his exact quantity to Stage 3b |
| Output files named “Acer” | Stage 3b files were `Acer.*` | WSL sets a variable `NAME` to the computer's name, and the script used `NAME` | Script now uses its own variable name |
| Wrong beam spot in early setup | Kanak's 50 µm radius | That is the commercial machine's spot; the AMMT's corrected spot is 85 µm | Radius is fitted to the measured pool, and the true spot is used as a check |

## Part 14 – Limitations, open items and what comes next

**Limitations to state honestly** (each is known, small or explained, and none blocks using the model):

1. **Grain shape is under-resolved.** At laser-track gradients ExaCA cannot decide grain competition correctly at any practical cell size (Part 11). Grain size, count and texture are reliable; elongation and tilt are less so.
2. **One real grain map.** The quantitative comparison rests on one EBSD cross-section with 40 grains, from one case (B). It is NIST's example track, which is about 10% wider than NIST's average Case B pool.
3. **Simplified heat source.** The temperature history comes from a conduction-only formula: no flowing liquid, no latent heat. Tuning it to the measured pool compensates for the pool size, but not for every detail of its shape. For Case B it needed a smaller beam radius than the real one.
4. **Kanak's exact inputs are not available.** He no longer has them. The reproduction uses his published Table 1, checked against his repository's settings, and how his experimental curve was processed is not known.
5. **No fragmentation.** ExaCA cannot model broken-off dendrite branches. This does not matter for these NIST tracks, but it may matter for a stirred melt pool (such as one with a magnetic field) in the thesis application.

**Open items (optional; nothing is blocked):**

- **NIST, Traces 5 and 10.** Maureen Williams (NIST) has been asked for the EBSD maps. If they arrive, they give Case A its own measured map, a second Case B map on the official track, and the chance to show that one set of settings predicts two different cases.
- **Kanak's files**: closed. He replied that only his GitHub repository remains; both his published and repository settings have been run (see the Kanak reproduction part).

**What comes next.**

1. **The validation chapter** of the thesis, built from this document and the four figures.
2. **A short update for Sourav Saha** at the next meeting: what was done, the four figures, and five questions (the application material, whether this validation is enough for the paper, contact with Kanak, a separate validation paper or not, and access to a bigger computer).
3. **The application.** Use the validated settings on the thesis melt pool. That needs: the material and case (to be decided), its growth law, the temperature history from my partner's CFD model, and a computer with about 25 GB of memory for a full bead.

## Part 15 – Glossary

| Term | Simple meaning |
| --- | --- |
| Absorptivity (η) | The share of laser power the metal actually soaks up; the rest bounces off |
| AM-Bench | NIST's set of public test experiments for additive-manufacturing models |
| AMMT | NIST's own research laser machine, which made the tracks studied here |
| Annealing twin | A thin band inside a grain where the crystal is flipped by exactly 60° |
| Aspect ratio | How long a grain is compared with how wide (length ÷ width) |
| Baseplate (substrate) | The solid metal plate under the melt pool, with its own grains |
| Beam radius | Size of the laser spot, measured where brightness falls to about 13.5% of the centre |
| Calibration | Adjusting unknown numbers in a model until it matches a measurement |
| Cell | One tiny cube in ExaCA's grid |
| Cell size (Δx) | Width of one cell; 0.625 to 2.5 µm here |
| CET | Columnar-to-equiaxed transition: the switch from long grains to round grains |
| CFD | Computational fluid dynamics: computer simulation of flowing liquid and heat |
| Columnar grain | A long, thin grain, like a pencil |
| Cooling rate | How fast the temperature falls, in kelvin per second |
| D4σ | A standard way of measuring a laser spot's diameter |
| Dendrite | The tree-like branches a crystal grows as it freezes |
| EBSD | Electron backscatter diffraction: a microscope method that measures each spot's crystal orientation |
| Eagar–Tsai model | A textbook formula for the temperature around a moving Gaussian heat spot |
| Epitaxial growth | New solid continuing the grain of the solid beneath it, copying its orientation |
| Equiaxed grain | A roughly round grain, as wide as it is tall |
| ExaCA | The cellular-automaton program that grows grains on a grid |
| Fragmentation | Dendrite branches breaking off and starting new grains |
| Gaussian beam | A beam brightest in the middle and fading smoothly to the edges |
| Grain | One crystal in a metal, with all its atoms in one pattern |
| Grain boundary | The line where two grains meet |
| Grain competition (selection) | Grains racing to grow; the best-pointed ones win and crowd out others |
| GrainID | ExaCA's label number for each grain |
| Hunt–Gäumann theory | The classic formula for when grains switch from columnar to round |
| IN625 (Inconel 625) | The nickel-based alloy used in the NIST experiment |
| IRF (interfacial response function) | The rule that turns undercooling into growth speed |
| Kokkos | A library that lets ExaCA use many processor cores at once |
| LayerID | ExaCA's marker for whether a cell melted (−1 = never melted) |
| Liquidus | The temperature above which the metal is fully liquid (1623 K for IN625) |
| Mackenzie distribution | The spread of angles between neighbouring grains when all grains are randomly turned |
| Melt pool | The small moving pool of liquid metal under the heat source |
| Microstructure | The sizes, shapes and orientations of all grains together |
| Misorientation | An angle between two directions; here, between a grain's fast direction and straight up, or between two neighbouring grains |
| MRD (multiples of random) | How common something is compared with perfectly random grains; 1 = random |
| NIST | The US National Institute of Standards and Technology |
| Nucleation | A brand-new grain starting inside the liquid |
| Nucleation density (N₀) | How many possible starting spots there are per cubic metre |
| Orientation | Which way a grain's crystal pattern is turned |
| Percentile (5–95%) | The range covering the middle 90% of results |
| Release build | A program compiled with full speed optimisation |
| Seed (random) | The starting number for random choices; different seeds give different but equally valid runs |
| Solidus | The temperature below which the metal is fully solid (1563 K for IN625) |
| Texture | A shared preferred direction among grains; random texture means none |
| Thermal gradient (G) | How fast temperature changes with distance, in kelvin per metre |
| θ\_min | The smallest direction difference between two grains that ExaCA can judge correctly |
| Time step (Δt) | How far forward in time ExaCA moves in each update |
| Undercooling (ΔT) | How far below its freezing point the liquid is |
| Validation | Checking a model against real measurements |
| Verification | Checking that a program solves its own equations correctly |
| VTK file | The file type ExaCA writes, readable in ParaView or Python |
| WSL | Windows Subsystem for Linux: Linux running inside Windows |
| ⟨100⟩ directions | The six cube-edge directions along which these crystals grow fastest |

## Part 16 – References, and exactly what was taken from each

Page numbers and volumes not shown here should be checked against the PDFs before they go into the thesis.

### The paper being followed

| Reference | What was taken from it |
| --- | --- |
| Kanak et al. 2026, International Communications in Heat and Mass Transfer 179, 112194 (arXiv 2511.15725) | ExaCA settings (Table 1); the NIST Case A comparison; Fig. 3f peaks (2.40 at 42.5° model, 2.38 at 45.5° experiment), reproduced in Stage 3b |

### NIST experiment and measurements

| Reference | What was taken from it |
| --- | --- |
| NIST AMB2018-02 description page (AM-Bench 2018) | Plates, cases, programmed and true powers, the corrected spot size (D4σ 170 µm), the example Case B EBSD map and its drawn pool boundary (Figure 8) |
| NIST AMB2018-02 substrate material certificate | Alloy composition; ASTM grain size 8 |
| Lane et al. 2020, Integrating Materials and Manufacturing Innovation | Measured pool width, depth and length for each case (Table 4); used to tune the heat source |
| Stoudt et al. 2020, Integrating Materials and Manufacturing Innovation 9, 54–69 | EBSD of tracks 3, 5 and 10; columnar epitaxial grains; no preferred orientation |
| Levine et al. 2020, Integrating Materials and Manufacturing Innovation (“Outcomes and conclusions from the 2018 AM-Bench…”) | NIST judged the grain challenge by eye; nucleation negligible in these tracks |

### Material data and models of the same tracks

| Reference | What was taken from it |
| --- | --- |
| Gan et al. 2019, Integrating Materials and Manufacturing Innovation 8, 178–193 | IN625 properties (Table 1): density, solidus, liquidus, conductivity and specific heat |
| Kollmannsberger et al. 2019, Integrating Materials and Manufacturing Innovation 8, 167–177 | A conduction-only model reaches about 7% of NIST's pool sizes; supports the analytical heat source |
| Robichaud et al. 2019, Integrating Materials and Manufacturing Innovation | A CA grain model of the same tracks; CFD also under-predicts Case B depth (30.7 vs 36 µm) |

### ExaCA developers' papers

| Reference | What was taken from it |
| --- | --- |
| Rolchigo, Plotkowski & Belak 2021, Computational Materials Science 196, 110498 | Earlier CET check against theory (like Stage 2) |
| Rolchigo et al. 2022, Computational Materials Science 214, 111692 (the ExaCA paper) | How ExaCA works; its first validation |
| Rolchigo, Carson & Belak 2022, Metals 12, 324 | Sensitivity of grain size to nucleation and plate grain size |
| Knapp et al. 2023, Computational Materials Science 218, 111904 | Same NIST tracks, by-eye comparison; the origin of Kanak's settings; AMMT beam radius 85 µm |
| Rolchigo et al. 2024, Additive Manufacturing 81, 104024 | ExaCA's side-branching weakness |
| Rolchigo et al. 2025, ExaCA v2.0 (preprint) | Cell size changes texture; ExaCA v2 features |
| Rolchigo et al. 2025, Computational Materials Science 249, 113648 | The θ\_min resolution criterion and IN625 constants a = 0.00137, b = 1.42004 (Part 11) |
| Rolchigo et al. 2026, International Journal of High Performance Computing Applications (model credibility) | Their comparison was “qualitative”; their call for more measures and YZ sections |

### Classic theory

| Reference | What was taken from it |
| --- | --- |
| Hunt 1984 and Gäumann et al. 2001 | The CET formula and limits used in Stage 2 |
| Gandin and Rappaz (1990s) | The decentred-octahedron growth method inside ExaCA |
| Mackenzie 1958 | The angle distribution between randomly turned cubes (Stage 3b) |
| Rosenthal 1946; Eagar and Tsai 1983 | The moving heat-source formulas in Stage 3 |
| Pineau et al. | The tip-undercooling fix suggested for the resolution limit |

### Records in this project

- “ExaCA Model Validation – Step-by-Step Runbook”: every command and result.
- Project note “exaca-validation-literature-gap.md”: the comparison with earlier papers.
- The validation kit `exaca-validation-kit2.zip`: all scripts, so every number here can be re-run.
