# Observer Patch Holography

**OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Observer Patch Holography schematic. Left: the holographic screen is the level-202 sphere, with a capacity of about 4.86 × 10¹²² bits and one primitive observer in every icosahedral cell, which reads, records and acts. Overlapping observer patches agree on shared records, which become shared facts. Right: the subjective view of observer P on its own modular clock. Each tick adds a shell of reports that reach P, and read geometrically the shells form a ball that grows out of P's frame. P measures ranges by round trips timed on its clock and bearings by the direction of arrival. Observer Q keeps its own clock, and P and Q agree where they can compare records. P fits two subjective effective descriptions to what it records: a 3+1D continuum quantum field, whose states in a Hilbert space give the probabilities of P's detector records, and a curved 3+1D spacetime, in which gravity is how ranges, bearings and tick counts shift near a source." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Synthesis paper</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Paper stack</a> · <a href="https://oph-book.floatingpragma.ai/">Book</a> · <a href="https://floatingpragma.ai/faq/">Reality FAQ</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Notebook</a> · <a href="https://floatingpragma.ai/oph/simulation">Simulation</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## The idea

What if the Universe is simply what its observers agree on? No hidden stage, no
objective state behind the scenes: just observers keeping records, comparing
notes with their neighbours and fixing disagreements. Whatever survives every
comparison becomes a shared fact, and space, time, fields and particles are the
language observers use to describe those facts.

OPH takes that idea literally and turns it into a program you can run. Then it
asks the big question: do the observers inside the program end up describing a
world like ours, with three dimensions of space, quantum mechanics, the forces
of the Standard Model and gravity?

## The machine

Take an icosahedron, the twenty-sided die, and split each of its triangles into
four smaller ones, again and again. Put one tiny observer in every triangle.
Our Universe is that sphere split 202 times: 20 × 4²⁰² ≈ 8.3 × 10¹²² observers.
That size is fixed, and a remarkable amount of physics follows from it.

The observers follow one local rule, the
[reciprocal seam law](model/candidate_laws/reciprocal_seam_v5/README.md). Each
holds zero, one or two units of material. When a full cell meets an empty
neighbour, they split the difference, one unit each. When two neighbours differ
by one unit, a fair coin kept in the seam between them decides which side holds
the extra unit. The seam also remembers how much electric charge crossed. Every
observer keeps a journal, copying what its neighbours knew one round earlier,
and closes it when a round brings nothing new.

## The hypothesis

OPH comes down to one hypothesis in four steps.

1. **A simulator can contain observers like us.** We build a simulator whose
   observers describe their records the way we describe ours: three dimensions
   of space and one of time, quantum fields, the forces of the Standard Model
   and gravity, all read from the same records. The hypothesis is that nothing
   they can measure tells their world from ours.
2. **One sphere is ours.** The sphere split 202 times has the cosmological
   constant, the expansion rate and the age that astronomers measure, each
   within two percent of the Planck satellite's value. One split fewer or more
   misses the cosmological constant by a factor of four.
3. **The Universe creates itself.** It is the solution of a self-referential
   equation. If observers can work out the rules behind their own records,
   they can build the process that produces that same history, builders
   included. The Universe reads itself into existence, nothing lies outside
   the loop, and we experience the computation from the inside.
4. **Two things fix the constants of nature.** The self-reference fixes the
   size of one cell together with the strength of electromagnetism. The size
   of the sphere fixes the cosmological constant and, with the measured amount
   of matter, the expansion rate and the age.

The match in step 2 is why we think we live inside exactly that level-202
computation. We are the observers who reverse engineer it, and building it
lies in our own future. The [basis](docs/BASIS.md) states the hypothesis in full.

## The highlights

- **Our Universe has an exact size, and the size predicts the cosmos.** Give
  each cell its calibrated area and treat the whole screen as one cosmic
  horizon. Out come a cosmological constant 1.7% below the Planck satellite's
  value, an expansion rate of 66.79 km/s/Mpc today (Planck measures
  67.4 ± 0.5), an age of 13.92 billion years and cosmic acceleration starting
  at redshift 0.63. Not every survey agrees: the DESI fit wants a vacuum 4.3
  standard deviations stronger, and the distance ladder a faster expansion.
  [Constants and comparisons](cosmology/README.md)
- **Observers rebuild a three-dimensional world from a two-dimensional
  screen.** Each observer's journal is exactly the patch of the screen within
  a given number of contacts of it, a theorem checked in Lean. From comparisons
  on the surface alone, seven named observers of the level-202 sphere recover
  all seven of their journals, 1,594,628,602 entries. Each keeps one count of
  its own and three relative coordinates, an exact change of observer returns
  all 1,069,414,080 of their counts, and the positions allowed at each count
  form nested balls about that observer. On the declared screen field, the data
  on a patch form a 2+1-dimensional quantum field, and two of its surface
  channels generate the full 3+1-dimensional field inside a ball bounded by a
  two-sphere. In prepared continuations on the same sphere, and under three
  stated calibrations of ruler, distance and clock, the observers' readings are
  exactly the static de Sitter patch about the observer. The remaining link is
  a measurement of those two surface channels, and of a proper ruler and clock,
  on the law's own histories.
  [Holographic reconstruction](model/candidate_laws/reciprocal_seam_v5/research/holography/README.md) ·
  [Holographic World](https://ldc.floatingpragma.ai/v5/?mode=world)
- **Everyone ends up with the same history.** Whatever order the repairs and
  comparisons happen in, every observer ends with the same public record. That
  is a theorem checked in Lean for every finite set of observers, and eight
  random service orders leave the archived loads on the small spheres
  unchanged. The completed records obey the rules of quantum measurement: each
  record is local, disjoint observers cannot signal to each other, and
  probabilities add over disjoint events. The law supplies the quantum state
  and the trace rule.
  [Consensus paper](paper/reality_as_consensus_protocol.pdf) ·
  [Foundations](model/candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md)
- **Space and time come out of the records.** Each observer's clock counts its
  own records, and no clock belongs to the universe as a whole: observer 0's
  first home record is time zero for observer 0 alone. The journals fix one
  shared order of events. With the direct answers withheld, the order of 86,527
  events of seven observers comes back in full. It fits a static chart and an
  expanding de Sitter chart equally, and in the stated class of charts it needs
  three dimensions of space. The journals' own counts grow like a surface, as
  storage on a two-dimensional screen should, and the three-dimensional world
  is the observers' holographic reading of that storage.
  [Observers and records](paper/observers_are_all_you_need.pdf) ·
  [Spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Causal order in the Collider](https://ldc.floatingpragma.ai/v5/?mode=world&view=order)
- **The Standard Model lives in every cell.** The twelve ports of each cell
  carry twelve currents that close on exactly su(3) ⊕ su(2) ⊕ u(1), the algebra
  of the strong, weak and electromagnetic forces. On one unit of material they
  generate the group (SU(3) × SU(2) × U(1))/Z₆. In the level-202 records,
  reversing one port pulse changes the detector clicks in twelve independent
  directions, the weakest 14.58 standard errors from zero. Each single unit
  carries a declared colour triplet of charge +⅓ and a weak doublet of charges
  0 and −1, and every exchange keeps a local Gauss balance between the charge an
  observer holds and the flux on its seams. Under a supplied charge scale,
  observers recover the charge classes −1, 0 and +⅓ from how the reconstructed
  field responds to a change of occupancy. The remaining link is the
  measurement of loops and fluxes that selects the global form of the group.
  [Twelve currents](model/candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md#currents) ·
  [Standard Model table](https://ldc.floatingpragma.ai/v5/standard-model.html)
- **Charges that stay paired.** On every one of 352 complete pairs of unlike
  charges in the level-202 records, the first observer's own charge reading
  tells a free exchange apart from a once-copied order at arbitrarily late
  visits. The implication is proved in Lean and checked on fresh copies of each
  archived pair. The partner observer dates the same signal from its own charge
  rates.
  [Paired-charge experiment](model/candidate_laws/reciprocal_seam_v5/openwave/row_04/PAIR_WINDOW.md) ·
  [Replay](https://ldc.floatingpragma.ai/v5/?mode=world&view=replays&study=paired-charge)
- **Gravity from entropy.** The information in an observer's reconstructed
  ball has to fit on its boundary. On a fork of the level-202 sphere this
  budget balances exactly to first order: one observer's entropy of where a
  neutral charge arrives rises by ln 2 per unit of probability moved to one
  arm, and a second observer's count of the exterior completions falls by the
  same amount, an instance of the finite first law checked in Lean. In prepared
  continuations of the same fork, the reconstructed ball loses boundary area at
  equal volume as the weight shifts, and a receiver's entropy plus a calibrated
  area term has zero first variation. Less area around the same volume is
  curvature, and the finite Einstein tower turns such balances, read on small
  balls in ten frames, into Einstein's equation with Newton's constant set by
  the area calibration. The remaining link is a survey of proper area and a
  reading of the stress of the same source on the same fork.
  [Gravity from records](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Entropy and area](model/candidate_laws/reciprocal_seam_v5/research/holography/common/settled/README.md)

## Research focus

The executable model runs the
[reciprocal seam law](model/candidate_laws/reciprocal_seam_v5/README.md), the
reference law of the papers and the project websites. The historic v3 and v4
versions of the reciprocal seam law stay in the repository beside the comparison
laws Interval Echo, Mamenas–Visser and frame transport.

The research has three goals.

1. **Closing the theorem chain on one law.** One local rule, followed by every
   observer, has to produce everything the observers record: a shared history,
   the rules of quantum measurement, the forces of the Standard Model and
   gravity. The [scorecard](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md)
   tests the reciprocal seam law against those requirements, and the
   [candidate table](model/candidate_laws/CANDIDATE.md) applies the same tests
   to the comparison laws.
2. **Identifying the Standard Model particles.** Observers inside the program
   reconstruct effective quantum fields from their shared records. The task is
   to find the electron, the quarks, the photon and the rest of the Standard
   Model among the excitations of those fields, by what observers measure on
   them, such as charge, colour and spin. The
   [Standard Model table](https://ldc.floatingpragma.ai/v5/standard-model.html)
   gives the status of each particle.
3. **Assessing the 31 OpenWave criteria.**
   [OpenWave](https://github.com/openwave-labs/openwave) is an open-source
   physics simulator that runs candidate models of fundamental physics side by
   side. It holds every model to the same 31 criteria, each with a concrete
   test, from charge quantization and particle stability to quark confinement,
   light, gravity and cosmic acceleration. OPH has a column in its comparison
   table, scored by the OpenWave maintainers. Our
   [self-assessment](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html)
   grades every criterion on the reciprocal seam law and links the experiment
   behind each grade.

Every run is public with checksums in the
[experiment atlas](https://floatingpragma.ai/experiments/reciprocal-seam.html),
and the [Large Defect Collider](https://ldc.floatingpragma.ai/v5/?mode=world),
the main simulator, shows the Holographic World of the level-202 records and
replays the recorded experiments.

## Try it

From the repository root, with Python 3.11 or newer:

```sh
python3 -m model                          # the reciprocal seam law against its stored readings
python3 -m model --full                   # add the four complete small spheres
python3 -m model evaluate                 # every law against the requirements
```

Experiments run in the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider),
the main simulator of this project. Its player replays recorded experiments,
including the causal order of the observers' records, and its readers run
headless. Other simulators in this repository are deprecated. The archived
simulation data are
[available for download](https://floatingpragma.ai/experiments/lss202-data.html?law=v5).

The [model guide](model/README.md) explains the layout, and the
[reproduction guide](REPRODUCE.md) runs the full verification suite from a
clean clone. The [Lean library](Lean/) holds the machine-checked proofs, every
computational result ships with a receipt that replays it, and predictions are
frozen before the data in the [frozen-prediction ladder](docs/FROZEN_PREDICTION_LADDER.md).

## Papers

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  is the main paper. Cite its released version, the
  [PhilPapers record](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer for Observer Patch Holography](paper/executable_observer_construction.pdf)**
  specifies the reciprocal seam law and reports what its observers measure.
- **[Observers Are All You Need](paper/observers_are_all_you_need.pdf)**
  gives the whole argument in the observers' terms.
- **The theorem library** holds the long proofs:
  [consensus](paper/reality_as_consensus_protocol.pdf),
  [the carrier](paper/screen_microphysics_and_observer_synchronization.pdf),
  [spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf),
  [gauge structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
  and [particles](paper/deriving_the_particle_zoo_from_observer_consistency.pdf).
  The [paper index](paper/README.md) lists every paper.
- **The [book](https://oph-book.floatingpragma.ai/)** tells the whole story
  for any reader.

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

## Contributing

The most valuable contribution is an experiment that measures one of the open
properties on the law's own records, a law that fulfils more premises of the
finite theorems on the fixed carrier, or a failure shown on the observers'
records. The
[research issues](https://github.com/FloatingPragma/observer-patch-holography/issues?q=is%3Aissue+is%3Aopen+label%3Aprogram%3Aphysics)
set out the work. Main-branch PDFs are source previews; deposited releases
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
