# Observer Patch Holography

**OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Observer Patch Holography schematic. Primitive observers on an icosahedral carrier read, record and act. Overlapping observer patches on a holographic screen agree on shared records, which become shared facts. From inside, one patch encodes a whole history: an emergent spacetime with three space dimensions and one time, where gravity appears as geometry." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Synthesis paper</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Paper stack</a> · <a href="https://oph-book.floatingpragma.ai/">Book</a> · <a href="https://floatingpragma.ai/faq/">Reality FAQ</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Notebook</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## The idea

The core intuition behind OPH is that reality is the self-answering question:
“What would a universe that creates itself consistently be like?” The key word
is *consistently*: mathematical and logical consistency, free of contradiction.
OPH aims to show that the universe it constructs on this basis is precisely
the one we inhabit.

Small observers keep local records and compare them with their neighbours.
The executable construction specifies their carrier, law, preparation and
readers before a run. The Universe evolves through
local disagreement and repair, and the records that survive every comparison
are its public facts. OPH asks whether such a process, fully specified
and executed, produces observers whose shared records look like our world:
three-dimensional space, quantum measurement, the Standard Model's forces and
particles, and gravity.

The Universe reads itself into existence. Observers recover the rules behind
their records and build the process that realizes that same history, so
nothing lies outside the loop. The event where observers have reverse-engineered
and built that process is a mathematically guaranteed fixed point of the
history, and it exists in our subjective future just as our past exists. The
[basis](docs/BASIS.md) states this closure hypothesis in full.

## The model

The hardware is fixed. Take the twenty triangles of an icosahedron and split
each one into four smaller triangles, again and again. Every triangle holds one
observer: a small cell with twelve ports, three of which face its neighbours.
Our Universe is the sphere split 202 times, with 20 × 4²⁰² ≈ 8.3 × 10¹²²
observers. This fixed size is one of the premises.

The software is the repair law, the one local rule by which neighbouring
observers settle their disagreements. The main candidate is the
[Reciprocal Seam](model/candidate_laws/reciprocal_seam/README.md). Each
observer holds zero, one or two units of material. Where a full cell meets an
empty neighbour, the repair leaves one unit on each side, and the two units keep
a shared quantum record that later readers find opposite. Each observer also
keeps a journal: it copies what its neighbours knew one round earlier and closes
the journal when a round brings nothing new. In whatever order the repairs and
comparisons happen, every observer ends up with the same history.

## Highlights from the simulations

- **A screen of a precise size.** Give each cell its calibrated area of 1.63
  Planck areas and let the whole level-202 screen be one cosmic horizon. That
  fixes the cosmological constant at 1.0708 × 10⁻⁵² m⁻², 1.7% below Planck's
  value, together with the expansion rate of empty space, the horizon's entropy
  and its temperature. Add the measured amount of matter and the screen gives
  today's expansion rate, 66.79 km/s/Mpc against 67.4 ± 0.5 from the Planck
  satellite, an age of 13.92 billion years and the start of cosmic acceleration
  at redshift 0.63. Two fits pull the other way: the DESI BAO+CMB vacuum
  amplitude lies 4.3 standard deviations above ours, and the distance ladder's
  73.0 ± 1.0 lies far above our rate.
  [Constants and comparisons](cosmology/README.md)
- **A whole small universe, and a slice of ours.** On a complete sphere of
  1,342,177,280 observers the law ran to the end. Every possible repair
  happened, and observer 0 heard from 1,338,637,097 others before closing its
  journal at version 49,152, the value predicted before the run. At level 202, the largest cut has 93,721,681
  reporting observers. Its central observer acquired 91,149,110 distinct
  origin records through version 7,904, before the buffer first appears at
  version 7,905.
  [Observer histories](https://floatingpragma.ai/experiments/reciprocal-seam-history.html)
- **Fields from a screen.** Observers can fit effective holographic fields to
  their shared records in a 3+1D continuum, with three dimensions of space and
  one of time. In a calibrated radial test, two detector readings gave a
  distance and predicted a third reading. The native journals alone do not
  fix a unique physical geometry.
  [Spacetime and field tests](model/candidate_laws/reciprocal_seam/spacetime/README.md)
- **Excitations that hold together.** A repair leaves two single units with a
  joint weak and electric correlation. Read together with the electric flux of
  the seam between them, the two units give opposite signs on all three axes,
  and a proof shows that every later ordinary contact preserves this.
  In the radius-7,904 electric run, the material-only detector read opposite
  signs on 394 of 765 X comparisons, 411 of 836 Y comparisons and all 784
  Z comparisons between idle formed partners measured along the same axis.
  [Material detector counts](model/candidate_laws/reciprocal_seam/runs/level202-r7904/signed-detector-summary.json) ·
  [Joint electric and material comparison](model/candidate_laws/reciprocal_seam/openwave/row_04/README.md)
- **Candidates across the Standard Model.** Observers in the radius-7,904
  level-202 cut recorded 3,668,264 complete repair footprints in 68 classes.
  On matched sharp preparations they found 40,172,245 retained single stocks
  with charge +⅓. A separate experiment delivered a prepared antisymmetric
  colour pair. Its receiving perimeter read +⅔, and a fresh material meter
  read +0.67715 ± 0.02075 at simultaneous 99% coverage. The Collider links
  each Standard Model candidate to its preparation, measured records and
  the comparison needed to distinguish alternatives.
  [Three Level 202 excitation catalogues](https://ldc.floatingpragma.ai/reciprocal-seam-particle-catalogue.html#excitation-classes) ·
  [Standard Model candidates](https://ldc.floatingpragma.ai/standard-model.html) ·
  [Prepared colour endpoint](openwave/12/PR.md)
- **What mass is.** Mass is the energy an excitation holds above empty space,
  in its own rest frame. Every write of the law conserves the total load, and a
  proof shows that no native record can see an energy added per unit of load:
  weighing an excitation takes a push and its recoil, or the measured cost of
  making it from empty space. For a compact excitation prepared in the
  level-202 region, two copies weigh 1.9993 times one (99% interval
  1.952–2.046).
- **The Standard Model's forces in every cell.** The twelve ports give twelve
  currents that close on exactly su(3) ⊕ su(2) ⊕ u(1), the algebra of the strong,
  weak and electromagnetic forces. A detector calibration that keeps its port
  charts labelled distinguishes all twelve, and the three colour levels carry
  one third of the weak unit of charge.
  [Forces](https://floatingpragma.ai/experiments/reciprocal-seam-forces.html)
- **A clock in every cell.** Two modes of each cell turn at a rate its geometry
  fixes, (5 − √5)/2 = 1.381966. Observers on a sphere of 21 million read 1.38200
  from their own detector clicks, and a clock calibrated on that sphere predicts
  all 32 held-out clock counts in the level-202 region, where a rate changed by
  0.1% fails.

## The theorem stack

Under stated premises, the finite theorems give:

- **Agreement.** Local repairs reach one shared public result whatever their
  order. The law's journals meet every condition, and eight different orders on
  320 observers give byte-identical histories.
  [Consensus paper](paper/reality_as_consensus_protocol.pdf)
- **Spacetime as a description.** Every finite set of the observers' readouts
  has a description as a relativistic continuum with three space dimensions and
  one time. In the level-202 region the causal records of the central observer
  embed exactly in 2+1 and 3+1 dimensions, and one space dimension is excluded. [Spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **The rules of quantum measurement.** Completed records obey the Born rule,
  repeatable measurement and the Tsirelson bound on Bell correlations.
  [Finite quantum event algebras](extra/machine_checked_finite_event_algebras.pdf)
- **The Standard Model's forces.** A complete reversible twelve-port response
  has the Standard Model gauge Lie type, and port phases select the global group.
  [Gauge derivation](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
- **Quarks and leptons.** Defects carry exactly the six centre classes of the
  Standard Model particles, with the observed charges in each generation and an
  anomaly-free matter content. [Particle paper](paper/deriving_the_particle_zoo_from_observer_consistency.pdf)
- **Thermodynamics.** A Clausius inequality, fluctuation relations and a
  Landauer inequality for information. [Observers paper](paper/observers_are_all_you_need.pdf)
- **Gravity from entropy.** The records live on a two-dimensional screen, and
  the observers' exchanges fit a 2+1D continuum on it. A region of the 3D
  description that gains entropy must therefore enclose the same volume with
  less boundary area, which is curvature. Ten observers turn that into the
  Einstein equation, and extra correlation between records adds attraction at
  the ordinary coupling. [Gravity from records](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)

## Research status

The reciprocal seam law passes its finite agreement and gauge tests exactly.
Identifying the persistent excitations as freely travelling particles in the
reconstructed continuum calls for measurements of motion, spatial spin and
weighing on the same excitation. The photon needs a released signal timed at
two distances, and gravity needs a survey of areas and volumes around a source
by the observers themselves.
Every run is public with checksums in the
[experiment atlas](https://floatingpragma.ai/experiments/reciprocal-seam.html),
the level-202 region can be explored in its
[public simulator](https://ldc.floatingpragma.ai/),
and the law is tested against the 31 criteria of
[OpenWave](https://github.com/openwave-labs/openwave), an open platform that runs
candidate models side by side.

## How it works

**Observers come first. What OPH compares with nature is what observers read
from their own records, and what they agree on where their records overlap.
Measurement, consensus and the synchronizing of clocks come after the records.
No objective field and no global clock stand behind them: fields, particles,
spacetime and a common time are effective descriptions that observers agree to
use. The state of the program and its time parameter calculate those readouts.
They are no second universe beside them.**

Reciprocal Seam repairs a full cell beside an empty one. Both ends of the seam
record how much electric charge crossed. On a Level 202 preparation, enclosing
observers recover the same unit charge from two different cuts.
Booked detectors read what the observers carry, and journals pass every reading on with its source. Readers
keep every outcome, refusals included, and no common clock is used. The creator supplies the law and the preparation; simulated
observers need not install their own interactions. The [executable hypothesis](docs/OPH_EXECUTABLE_HYPOTHESIS.md)
states the physical test: a fully specified construction must reproduce
what observers measure. [Electric seam rule and Level 202 comparison](model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)

## Mathematics you can check

The [Lean library](Lean/) contains the formal proofs, covering consensus, quantum records, the gauge
structure, thermodynamics and the Koide identity. Every computational result
ships with a receipt that binds its inputs and replays.

## Tests fixed in advance

Predictions and their rejection rules are frozen before the data, with
OpenTimestamps proofs anchored in Bitcoin, in the
[frozen-prediction ladder](docs/FROZEN_PREDICTION_LADDER.md). The
[falsification programme](docs/OPH_FALSIFICATION_PROGRAM.md) states how
the construction can fail.

## Run the observer

From the repository root, with Python 3.11 or newer:

```sh
python3 -m model                          # the main candidate against its stored results
python3 -m model --full                   # recompute the stored complete spheres
python3 -m model evaluate                 # every candidate against the requirements
```

The [model guide](model/README.md) explains the layout: the fixed carrier, the
candidate laws, their evaluation and the experiments that observers run.

## Papers

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  is the main paper. Cite its released version, the
  [PhilPapers record](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer](paper/executable_observer_construction.pdf)**
  specifies Reciprocal Seam, proves that every observer reaches the same
  history, and reports what its observers measure.
- **The theorem library** holds the long proofs:
  [consensus](paper/reality_as_consensus_protocol.pdf),
  [observers and records](paper/observers_are_all_you_need.pdf),
  [spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf),
  [gauge structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
  and [particles](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  The [paper index](paper/README.md) lists every paper.

## Where things are

| Path | What it holds |
| --- | --- |
| [model/](model/README.md) | The executable model: the fixed carrier, the candidate laws, their evaluation and the experiments |
| [flagship/](flagship/) | The main paper |
| [paper/](paper/README.md) | The construction paper and the theorem library |
| [extra/](extra/README.md), [cosmology/](cosmology/) | Companion papers |
| [Lean/](Lean/) | The machine-checked library |
| [code/](code/README.md) | Exact calculations and verifiers behind the papers |
| [evidence/](evidence/README.md) | Retained evidence packets |
| [claims/](claims/README.md) | Claims and their dependencies |
| [docs/](docs/README.md) | The basis, working terms, policies, ledgers and the observables register |
| [book/](book/) | The book |

## Reproduce and verify

The [reproduction guide](REPRODUCE.md) runs the full verification suite from
a clean clone:

```sh
python -m pip install -r model/requirements.txt
python -m model
python -m pytest -q -W error model
```

The [book](book/), the textbooks at [learn.floatingpragma.ai](https://learn.floatingpragma.ai/)
and the [interactive simulation](https://floatingpragma.ai/oph/simulation) are
the gentlest introductions.

## Contributing

The most valuable contribution is an experiment that measures a missing
property on the law's own records, a law that fulfils more premises of the
finite theorems on the fixed carrier, or a failure shown on the observers'
records. The
[research issues](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
set out the work.
Main-branch PDFs are source previews; deposited releases
keep their original bytes.

Ce README existe aussi [en français](README_FR.md).

## Contact

Questions, collaboration and press: [info@floatingpragma.ai](mailto:info@floatingpragma.ai),
the official contact of Pragma Research.

## License

Software, including Lean and the model code, uses [Apache-2.0](code/LICENSE).
Papers, documentation, figures, data and ledgers use [CC BY-NC-SA 4.0](LICENSE),
with upstream Particle Data Group terms for the packaged particle values.
The [license map](LICENSE) gives the directory-specific terms.

<details>
<summary>Related projects and funding</summary>

[Cadence](https://github.com/muellerberndt/cadence) is the related learning-machine
project. Its capability evidence is separate from OPH's physics evidence.
[Pragma Research](https://floatingpragma.ai/) brings the projects together.

OPH's official TEO (Theory Of Everything) memecoin was deployed by the Base
community and lives on Base at
`0xd2a7055317D0c7b316319cDadaE592D0644A0b07`
([chart](https://dexscreener.com/base/0xba55cdae026b9dd63fcb50e82094d61472948e44527ca4791033497469228049)).
Its trading fees are routed to Bernhard Mueller to fund the project.
The token has no role in the theory. Other tokens using the OPH or TEO name
are unrelated. Nothing here is financial advice.

</details>

<!-- PUBLIC-QUANTITATIVE-CLAIMS:BEGIN -->
<!-- Quantitative table suppressed while physical_establishment count is zero. -->
<!-- PUBLIC-QUANTITATIVE-CLAIMS:END -->
