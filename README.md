# Observer Patch Holography

**OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Observer Patch Holography schematic. Primitive observers on an icosahedral carrier read, record and act. Overlapping observer patches on a holographic screen agree on shared records, which become shared facts. From inside, one patch encodes a whole history: an emergent spacetime with three space dimensions and one time, where gravity appears as geometry." width="100%">
</p>
<p align="center"><b><a href="https://status.floatingpragma.ai/">Research status</a> · <a href="https://philpapers.org/rec/MUEFOC">Synthesis paper</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Paper stack</a> · <a href="https://oph-book.floatingpragma.ai/">Book</a> · <a href="https://floatingpragma.ai/faq/">Reality FAQ</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Notebook</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a></b></p>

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

## Research focus

The hardware of the model is fixed: a sphere of echosahedral cells, where each
cell is one observer and its twelve ports are its interfaces. The open piece is
the repair law, the one local rule an observer follows when its records
disagree with a neighbour's. Our research is a series of experiments that put
candidate repair laws to the test. Each one prepares something on the sphere,
lets the law run, and asks what the simulated observers read from their own
detectors and whether they agree.

Two laws compete on the same carrier. [Interval Echo](model/candidate_laws/interval_echo/README.md)
is the main candidate, and the [Mamenas-Visser law](model/candidate_laws/mamenas_visser/README.md),
found by Piotr Mamenas and Maarten Visser, is its close competitor. Each law
has a [scorecard](model/candidate_laws/CANDIDATE.md) against the
[shared criteria](model/evaluation/SCORECARD.md), the
[research status page](https://status.floatingpragma.ai/) lists every
observable OPH has to reproduce, and the laws also compete on
[OpenWave](https://github.com/openwave-labs/openwave), an open platform that
runs candidate models side by side.

## What the observers find

The observers in the model live inside a computation. Its ports, seams and
cells are hardware, and they are no space. Space, time, fields and particles
are how the observers describe the records they agree on, and that
description turns out to look a lot like our world.

- **A 3+1D continuum.** Observers reconstruct three directions of space from
  the clocks and detectors of stations they cannot tell apart by name.
  Refining how their signals are routed gives a flat continuum of three space
  dimensions and one time in which free waves travel, and the theorem library
  shows that the observers' readouts have a relativistic 3+1D description.
  [Chart and continuum theorem](model/experiments/seam_program/CLOCKED_FIELD.md)
- **Particles that hold together.** A pair of loads written on one seam stays a
  pair, with a probability that a theorem bounds on spheres of any size, and
  it travels from seam to seam. The same law without the agreement energy
  loses it. OpenWave's maintainers gave the main candidate partial credit for
  particle stability.
- **A photon candidate.** A charge parked on one cell changes what a probe
  several cells away records, and the opposite charge reverses the response.
  Cut the field in between and the effect is gone. The probes find a single
  oscillating component at the lowest frequency, and energy released at the
  source reaches distant receivers that stay silent without it.
  [Photon search](model/candidate_laws/interval_echo/openwave/photon_identity/README.md)
- **Electrons and their heavier cousins.** Send one unit of charge with its
  spin around an interacting ring, and two receivers on the far side read both
  the sign of the charge and the spin, entangled with a reference the sender
  kept. In the field construction for the charged leptons, observers whose
  frames are calibrated differently agree that one preparation holds three
  distinct charged lines, one per family.
  [Electron on a ring](model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/theorem_interfaces/interacting_chain/independent/README.md)
  · [Three charged families](model/candidate_laws/interval_echo/openwave/electron_field/lepton_family/face_frame/README.md)
- **Waves you can predict.** A change in the orientation of loaded port pairs
  travels from cell to cell. Two local coupling measurements predict its
  frequencies, and on three reserved boards every measured spatial profile
  passed its test.
  [Experiment](model/candidate_laws/interval_echo/openwave/submission/row_30_confirmation/README.md)
- **Operating the Standard Model's forces.** On a prepared five-level system,
  changing the order of two port operations changes what the receivers see,
  and the measured frequencies follow the gauge calculation.
  [Detector records and proof](model/experiments/interval_echo_gauge/port_phases/README.md)
- **Heat from fluctuations.** Energy jiggling between four small registers at
  equal temperature predicts how much heat flows once one end is warmed.
  Reversing the temperature difference gives the predicted response.
  [Measurements](model/experiments/interval_echo_consensus/refinement_cooling/dimer_band/heat_transport/README.md)
- **Gravity.** With Einstein gravity built into a simulation, observers
  calibrate on one quantum field and predict what radar and an area meter read
  for a second. Tidal arms tell the two polarizations of a gravitational wave
  apart. [Radar experiment](code/matched_einstein_limit/quantum_scalar_radar/README.md)
  · [Graviton search](model/candidate_laws/interval_echo/openwave/graviton_identity/README.md)

The [evidence ledger](model/evaluation/EVIDENCE.md#full-premise-register)
records which premises of the finite theorems each candidate fulfils.

## What comes out

Under stated premises, the theorem library and the finite constructions give:

- **Spacetime and fields as effective descriptions.** The field approximation assumes a radial interval, a hyperbolic evolution and an admissible readout menu. Identifying such a menu in Interval Echo is open.
- **Agreement and stable records.** Under explicit termination and consistency
  conditions, local repairs reach one shared public result whatever their order.
  In an Interval Echo run with 240 ports, two opposite orders each made 74
  repairs and reached the same minimum imbalance. The two runs could write
  different seams. [Observer counts](model/experiments/interval_echo_consensus/routed_counts/)
  · [Consensus paper](paper/reality_as_consensus_protocol.pdf).
- **The rules of quantum measurement.** Completed records obey the Born rule,
  repeatable measurement and the Tsirelson bound on Bell correlations, with a
  state that attains it.
  [Finite quantum event algebras](extra/machine_checked_finite_event_algebras.pdf).
- **The Standard Model's forces.** Under stated premises on complete reversible
  response and observer transport, the twelve-port response algebra has the
  Standard Model gauge Lie type, and port phases realize the global group.
  [Gauge derivation](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf).
- **Quarks and leptons.** The defects that repair leaves behind carry exactly
  the six centre classes of the Standard Model particles, and each generation
  comes out with the observed charges: three colours of up and down quarks, the
  electron and its neutrino. A specified matter representation gives an
  anomaly-free generation.
- **Thermodynamics.** Finite repair theorems give a Clausius inequality,
  fluctuation relations and an information Landauer inequality. Fair-coin seam
  repair is exact conditional resampling, so entropy never falls on binary
  populations while the complete tape keeps every bit.
  [Thermodynamics account](paper/observers_are_all_you_need.pdf).
- **Gravity.** A realized balance of records gives the Einstein equation.
  [Spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf).

## How it works

**Observers come first. What OPH compares with nature is what observers read
from their own records, and what they agree on where their records overlap.
Measurement, consensus and the synchronizing of clocks come after the records.
No objective field and no global clock stand behind them: fields, particles,
spacetime and a common time are effective descriptions that observers agree to
use. The state of the program and its time parameter calculate those readouts.
They are no second universe beside them.**

A fixed law acts on the registers of neighbouring ports. Under the
contrast-memory law it moves loads between them and lowers the energy of a
seam whose two observers agree. Readers keep every outcome, the outcome
"no pair" included. Each observer counts its own events, and no common clock
is used. The creator supplies the law and the preparation; simulated
observers need not install their own interactions. The [executable hypothesis](docs/OPH_EXECUTABLE_HYPOTHESIS.md)
states the physical test: a fully specified construction must reproduce
what observers measure.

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
python3 -m model run --law scalar_channel # another candidate on the same carrier
python3 -m model evaluate                 # every candidate against the requirements
```

The [model guide](model/README.md) explains the layout: the fixed carrier, the
candidate laws, their evaluation and the experiments that observers run.

## Papers

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  is the main paper. Cite its released version, the
  [PhilPapers record](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer](paper/executable_observer_construction.pdf)**
  specifies A-contrast-memory-spherical-v1, proves its binding theorem and reports the
  records its observers agree on.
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

The most valuable contribution is a candidate law that fulfils more premises
of the finite theorems on the fixed carrier, or a failure of a candidate shown
on its observers' records. The [scorecard template](model/evaluation/SCORECARD.md)
and the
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
