# The executable model

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

The [research rule](../AGENTS.md#closing-a-physical-premise) applies to every candidate. Establish a finite theorem's premises from the specified observers' records on the same construction, then use the theorem to infer the physical readouts within its error bound. The [published simulations](https://floatingpragma.ai/experiments/lss202-data.html) identify the law and the records available to the observers in each run.

The [Large Defect Collider](https://ldc.floatingpragma.ai/) is the main simulator. Run and replay experiments there, in its player or with its headless readers. Other simulators are deprecated, and the archived simulation data are available for download. [Collider source and run guide](https://github.com/muellerberndt/large-defect-collider)

The theory says the Universe is a very large network of very simple observers. Each one holds a few records and
compares them with its neighbours, and whenever two neighbours disagree they repair the difference between the two
of them. No observer sees the whole, and nothing stands outside. What the network settles on is its history, and
that history contains the observers who work out how the network is built.

This folder holds that network as a program. Its hardware is fixed: the spherical echosahedral federation. Its
software is a repair law, the simple local rule by which neighbouring observers settle their disagreements. The
reference law is the reciprocal seam law. Its historic v3 and v4 versions and the comparison laws Interval Echo,
Mamenas–Visser, frame transport, contrast memory and the scalar channel have their own folders. The shared template covers
the axioms and finite theorem premises on one process, the patch-clock and field experiments, the 31 OpenWave
phenomena and the Standard Model particle inventory. Each law's scorecard records its assessment on those
criteria. [Scorecard template](evaluation/SCORECARD.md) · [Candidate scorecards](candidate_laws/CANDIDATE.md)

The default executable runs [the reciprocal seam law](candidate_laws/reciprocal_seam_v5/README.md). Each triangular cell of the sphere hosts one observer with twelve ports and three gateways. On every contact that both ends enroll, the two observers record both incoming loads. Equal loads stay. A one-unit difference is placed by a fair bit kept in the private seam. A two-unit difference is repaired strictly into the weak doublet pair, one neutral and one negative unit. Every outcome writes the electric change E′ = E + q(u) − q(a) on the seam, and a whole exchange moves the stock with its charge, keeping a local Gauss balance. Each observer renews a journal from its neighbours' previous versions and seals it after an empty update. Every order of service gives the same journals and the same pass. On the Level 202 cut of 292,008,385 owners, seven named receivers share 152,773,440 origins over 1,594,628,602 journal entries. [Specification](candidate_laws/reciprocal_seam_v5/SPEC.md) · [Campaign and replay guide](candidate_laws/reciprocal_seam_v5/cloud/README.md) · [Holographic World](https://ldc.floatingpragma.ai/v5/?mode=world)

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
python -m model                                # the reciprocal seam law: local instrument checked against the stored readings
python -m model --full                         # add the four complete spheres of levels 1 to 4
python -m model run --law reciprocal_seam_v5 --level 1 --observer 0  # the home journal of observer 0
python -m model run --law interval_echo --full # the Interval Echo comparison law on 20, 80 and 320 cells
python -m model run --law scalar_channel       # the scalar-channel comparison law
python -m model list                           # the laws and their roles
python -m model evaluate                       # every law against the requirements
python -m model evaluate --criterion G2        # evidence for one criterion across the laws
python -m model carrier                        # the checks of the fixed carrier
python -m pytest -q model                      # every test
```

## What the reciprocal seam law shows

| Observable | What the observers read | Evidence |
| --- | --- | --- |
| Agreed histories | Every order of service gives the same journals and the same pass. Each journal seals after an empty update. | [Consensus proof](candidate_laws/reciprocal_seam_v5/Consensus.lean) |
| Journals are contact balls | Each observer's journal holds exactly the homes within a given number of contacts of it. | [Receipt shells](../Lean/Geometry/ObserverReceiptShells.lean) |
| Journals from the surface | Comparisons on the surface alone recover all seven Level 202 journals. Five exterior rings recover every first version and supplier slot of the shared origins. | [Surface reconstruction](candidate_laws/reciprocal_seam_v5/research/holography/receivers/SURFACE.md) |
| A view from inside | Each receiver keeps one count and three relative coordinates. An exact change of observer returns every count, and the positions allowed at each count are nested balls about that receiver. Four coordinates are the minimum for one fixed norm. | [Observer coordinates](candidate_laws/reciprocal_seam_v5/research/holography/receivers/README.md) |
| Causal order | With the direct answers masked, the order of 86,527 events returns in full. It admits a static and an expanding de Sitter chart, and in the stated class of charts it needs three spatial dimensions. | [Diamonds](candidate_laws/reciprocal_seam_v5/research/holography/diamonds/README.md) |
| De Sitter patch | Under three stated calibrations of ruler, distance and clock, the readings on prepared continuations of one fork take the form of the static de Sitter patch. | [Angular area and clocks](candidate_laws/reciprocal_seam_v5/research/holography/common/settled/sky/README.md) |
| Twelve currents | The twelve port currents close on su(3) ⊕ su(2) ⊕ u(1), and on one unit they generate (SU(3) × SU(2) × U(1))/Z₆. Reversing one port pulse changes the archived clicks in twelve independent directions. | [Foundations](candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md#currents) |
| Paired charges | On 352 complete pairs of unlike charges, one observer's charge reading tells a free exchange from a once-copied order at arbitrarily late visits. | [Paired charges](candidate_laws/reciprocal_seam_v5/openwave/row_04/PAIR_WINDOW.md) |
| Finite first law | On one fork the entropy of a neutral arrival and the count of exterior completions balance exactly to first order, and the record ceiling holds. | [First law](candidate_laws/reciprocal_seam_v5/research/holography/common/settled/firstlaw/README.md) |
| Area at fixed volume | In prepared continuations of the same fork the reconstructed ball loses boundary area at equal volume as weight shifts between two arms, and a receiver's entropy plus a calibrated area term has zero first variation. The finite Einstein tower turns such balances, read in ten frames, into Einstein's equation. | [Stationarity and contraction](candidate_laws/reciprocal_seam_v5/research/holography/common/settled/sky/STATIONARITY.md) |

The last column links the evidence for each row. Each result is a statement about one construction, with everything its makers supplied listed beside it. Each comparison law has its own premise evaluation in its folder.

## Supplied, and open

Supplied by the makers of the construction, and listed with every result: the preparation probabilities, enrollment
and ballots, the declared charge table, the electric supply on tie writes, detector calibration and the
calibrations of ruler, distance and clock; emitters, pulses and their strengths; the reference registers, guides,
readers and apparatus of the experiments. Open, and work in progress: the two surface channels and a proper ruler
and clock on the law's own histories, the survey of proper area with the stress of the same source, and the
premises the scorecard lists as open.
