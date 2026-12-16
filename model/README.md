# The executable model

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

The [research rule](../AGENTS.md#closing-a-physical-premise) applies to every candidate. Establish a finite theorem's premises from the specified observers' records on the same construction, then use the theorem to infer the physical readouts within its error bound. The [published simulations](https://floatingpragma.ai/experiments/lss202-data.html) identify the law and the records available to the observers in each run.

The [Large Defect Collider](https://ldc.floatingpragma.ai/) is the main simulator. Run and replay experiments there, in its player or with its headless readers. Earlier simulators are deprecated, and the archived simulation data remain available for download. [Collider source and run guide](https://github.com/muellerberndt/large-defect-collider)

The theory says the Universe is a very large network of very simple observers. Each one holds a few records and
compares them with its neighbours, and whenever two neighbours disagree they repair the difference between the two
of them. No observer sees the whole, and nothing stands outside. What the network settles on is its history, and
that history contains the observers who work out how the network is built.

This folder holds that network as a program. Its hardware is fixed: the spherical echosahedral federation. Its
software is a candidate for the native repair law, the simple local rule by which neighbouring observers settle
their disagreements. Finding the correct law is the open problem of the project. The shared template covers
the axioms and finite theorem premises on one process, the patch-clock and field experiments, the 31 OpenWave
phenomena and the Standard Model particle inventory. Each law's scorecard records its assessment on those
criteria. [Scorecard template](evaluation/SCORECARD.md) · [Candidate scorecards](candidate_laws/CANDIDATE.md)

[Reciprocal Seam v5](candidate_laws/reciprocal_seam_v5/README.md) is the lead research candidate. Both ends record incoming loads. A private fair bit selects the placement on an odd total. Run `python -m model run --law reciprocal_seam_v5 --check` for the registered comparisons.

The default executable runs [Reciprocal Seam v3](candidate_laws/reciprocal_seam/README.md), the active reference. Each triangular cell of the sphere hosts one observer with twelve ports and three gateways. Where an enrolled gateway joins a double and a vacancy, a strict repair leaves two single loads and records the signed electric transfer on the shared seam. The collar records the entering double. A joint measurement of the weak labels and the seam gives the singlet correlations. On a charge-balanced preparation, enclosing observers recover the charge from the sum of their outward seam readings. Each observer renews a journal from its neighbours' previous versions and seals it at the first comparison that adds nothing, and every accepted schedule gives the same journals. On the complete level-10 sphere of 20,971,520 observers, observer 0 seals at version 6,144. [Specification](candidate_laws/reciprocal_seam/SPEC.md) · [Simulations and records](candidate_laws/reciprocal_seam/RUNS.md)

## Cosmological carrier and calibrated postdictions

The architecture pins level **202**. Each of the twenty icosahedral faces has four children
per subdivision and one echosahedron per final triangle. This gives
exactly **20 × 4²⁰² cells**. On the stated area-calibrated horizon and flat
dust-plus-vacuum branch, the band from BAO distances and stellar ages admits only
this integer: levels 201, 202 and 203 give vacuum rates of 110.53, 55.27 and 27.63
km/s/Mpc. The smaller replays retain their declared levels. [Finite census](executable_model/spherical_carrier.py)

Run `python -m model cosmology` for the exact inventory and the
conditional horizon, vacuum and comoving-clock values. The screen area
A = 20 × 4²⁰² P⋆ ℓ_P² ≈ **3.52057 × 10⁵³ m²**, identified with one de Sitter
horizon, gives **Λ = 12π/A ≈ 1.070823 × 10⁻⁵² m⁻²**. The vacuum rate is **55.26745 km/s/Mpc**.
With the Planck benchmark matter fraction 0.3153, the stated flat
dust-plus-vacuum history gives **66.7912 km/s/Mpc** at the present epoch
and a comoving proper age of **13.9183 Gyr**. The vacuum horizon time is
**17.6920 Gyr**. These are fixed predictions of the design. The joint DESI BAO+CMB flat-ΛCDM
fit places the predicted amplitude 4.28 posterior standard deviations below its
mean, and the present rate lies 1.2 standard deviations below Planck's 67.4 ± 0.5
and 6.0 below the distance ladder's 73.04 ± 1.04.
The physical claim requires the calibrated cell area and the identification
of the whole screen with one de Sitter horizon.
[Executable postdictions](cosmology.py) ·
[Horizon implication](../Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean)

## What is where

| Folder | What it holds |
| --- | --- |
| [executable_model/](executable_model/README.md) | everything fixed for every law: the echosahedral cell, the federations of 20, 80 and 320 cells, their rotations and incidence, and the registry of laws |
| [candidate_laws/](candidate_laws/CANDIDATE.md) | one folder per law with its specification, implementation, tests, scorecard and evaluation receipt |
| [evaluation/](evaluation/README.md) | the shared criteria, [scorecard template](evaluation/SCORECARD.md) and evidence ledger |
| [experiments/](experiments/README.md) | programs that observers run with a candidate law: preparations, instruments and extended constructions |
| [benchmarks/](benchmarks/README.md) | phenomenological benchmarks on supplied architectures; they are no candidates |

Evidence prepared for an OpenWave row, and every filing to OpenWave, follows the
[OpenWave submission guidelines](../docs/OPENWAVE_SUBMISSION_GUIDELINES.md).

## Run it

```sh
pip install -r model/requirements-tests.txt
python -m model                                # Reciprocal Seam on 320 observers, checked against the stored run
python -m model --full                         # recompute the stored complete spheres of levels 1 to 4
python -m model run --law reciprocal_seam --observer 3  # one observer's material record and sealed journal
python -m model run --law interval_echo --full # Interval Echo on 20, 80 and 320 cells: reunion cohorts, patch records, port currents
python -m model run --law scalar_channel       # another candidate
python -m model run --law interval_echo --clock-trip 8 8   # five-bit clock, local hands and shared reunion
python -m model list                           # the candidates and their roles
python -m model evaluate                       # every candidate against the requirements
python -m model evaluate --criterion G2        # evidence for one criterion across the candidates
python -m model carrier                        # the checks of the fixed carrier
python -m pytest -q model                      # every test
```

## What the candidates show

| Observable | What the observers read | Candidate | Register row |
| --- | --- | --- | --- |
| Agreed histories | Every observer's journal reaches the same sealed history under every accepted schedule. Eight dispatch orders on 320 observers give one journal of 7,540 productive updates and 320 seals. | [Reciprocal Seam](candidate_laws/reciprocal_seam/experiments/causal_order/VERSIONED_REPAIR.md) | |
| Twelve current directions | The twelve port generators span su(3) ⊕ su(2) ⊕ u(1) on the five-level code. A compensated matter-only comparison on any one registered chart has rank ten. Keeping the 120 charts distinct gives calibration rank twelve across their combined records. The measured sphere rank has its own sampling bound. | [Reciprocal Seam](candidate_laws/reciprocal_seam/FINDINGS.md) | |
| Weak-pair phase | At each strict birth orientation the connected pair-and-flux detector reads opposite X, Y and Z signs with probability one. The reduced matter-only comparison has opposite-reading probabilities 1/2, 1/2 and 1 on those axes. | [Reciprocal Seam](candidate_laws/reciprocal_seam/DEFECT_CATALOGUE.md) | |
| A clock in every cell | Matched cosine and sine arrivals on the complete level-10 sphere give 1.381997 and 1.381940 for the gap (5 − √5)/2 = 1.381966 of two cell modes. | [Reciprocal Seam](candidate_laws/reciprocal_seam/CLOCKS.md) | |
| A clock carried by a patch | Both owners read a travelling nine-bit elapsed word and a home word on the same signed seam at reunion. The patch derives each handoff interval from its own repair record. | [Interval Echo](candidate_laws/interval_echo/SPEC.md) | finite guided comparison |
| Particle stability | A signed reading from five local queries on a two-tip spectroscopy guide persists at every fresh first read. All 32 simulated launches have projector weight above 0.9999994989 after the numerical allowance. The signed detector clicks with one eighth of that weight. Changing one physical tip during flight lowers every signed return below 0.515 at exposure 37. | [Interval Echo spectroscopy preparation](candidate_laws/interval_echo/openwave/review_packets/row_04/spectroscopy_release/METHOD_NOTE.md) | `ow-04-particle-stability`, Partial on the submitted pair |
| A clock inside an object | After a pulse the seam record of a cage swings at one line with no drive. An observer reads the line at 4.8990 of its own reference and reads the level difference of the two modes separately at the same value. | scalar channel | `ow-03-de-broglie-clock`, partial on a prepared clock |
| Emission of a light daughter | A lower parent and remote absorber tag the same low mode on powered 23- and 45-dimer guides. A separate signed read detects both charges before absorption. The direct absorber accepts only balanced charge. | [Interval Echo decay guide](candidate_laws/interval_echo/openwave/row_09_neutral/critical_emission/cycle_energy/README.md) | `ow-09-neutrinos`, light tagged mode |
| Neutral massive material | A released polar reversal has native rest cost 39.91317. At time 64 another owner detects the upper dimer in 81.03–81.12% of starts versus 0.47–0.60% on the unreversed host. | [Interval Echo polar rings](experiments/material_inertia/pair_spectrum/neutral_guide/polar_ring/README.md) | `ow-19-dark-matter-candidate`, internal host charge |
| Waves of an object | Two measured couplings and independently read wavelengths predict 22 finite-lattice frequencies on three board sizes within 0.000575 clock units. | [Interval Echo prepared strands](candidate_laws/interval_echo/openwave/submission/row_30_confirmation/README.md) | `ow-30-klein-gordon`, one-dimensional dispersion |
| What a reading leaves | Asking "is a pair there?" and asking "where is it?" give the same first answer and different later records. | contrast-memory reference | |

The last column names the row of the [observables register](../docs/registers/OBSERVABLES.json). Each result
is a statement about one construction, with everything its makers supplied listed beside it. Interval Echo shares the reference candidate’s seam operator and adds a patch clock. The scalar channel acts on a different state space. Each candidate has its own premise evaluation.

On the 20-cell Interval Echo federation, a patch in cell zero records whether
two initially separated loads reach the same seam and whether they return
after free release. Conditional on a positive first reading, 17 bookings
give simultaneous 99% lower bounds of eight positive gap frequencies and
36.72% of the prepared state's weight outside any two energy levels. A
single particle species can occupy many such levels.
[Public return records and all-size operator bound](experiments/interval_echo_encounter/README.md#how-many-frequencies-can-one-patch-measure)

## Supplied, and open

Supplied by the makers of the construction, and listed with every result: the preparation probabilities, enrollment,
ballots, detector calibration and clock exposures of the main candidate, the couplings `κ` of Interval Echo and `m` of
the scalar channel; emitters, pulses and their strengths; the reference registers, guides, gate selection, service cadence, readers and
apparatus of the experiments. Open, and work in progress: the premises the scorecard lists as open, a law that
fulfils them together, and the particle census of a frozen law.
