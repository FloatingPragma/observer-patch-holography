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
[reciprocal seam law](model/candidate_laws/reciprocal_seam/README.md). Each
holds zero, one or two units of material. When a full cell meets an empty
neighbour, they split the difference, one unit each, and the seam between them
remembers how much electric charge crossed. Every observer also keeps a
journal, copying what its neighbours knew one round earlier, and closes it when
a round brings nothing new.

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
- **We ran a whole universe, and a piece of ours.** On a complete sphere of
  1.34 billion observers the law ran to the very end: every possible repair
  happened, and observer 0 heard from 1,338,637,097 others before closing its
  journal at exactly the version predicted before the run. On the level-202
  sphere, our Universe's own, the largest simulated region holds 93.7 million
  observers, and its central observer collects 91,149,110 distinct records in
  its first 7,904 rounds, exactly what it would collect on the full sphere.
  [Observer histories](https://floatingpragma.ai/experiments/reciprocal-seam-history.html)
- **Everyone ends up with the same history.** Whatever order the repairs and
  comparisons happen in, every observer ends with the same public record. That
  is a theorem, and eight different orders on 320 observers give byte-identical
  journals. The completed records also obey the rules of quantum measurement:
  the Born rule and Tsirelson's bound on Bell correlations. A declared reader
  of a freshly formed pair obeys the Born and Lüders rules exactly.
  [Consensus paper](paper/reality_as_consensus_protocol.pdf)
- **Space and time come out of the records.** Each observer's clock counts
  its own records, and no clock belongs to the universe as a whole. The
  journals fix one shared order of events, and like every finite order it fits
  a smooth, curved spacetime with three dimensions of space and one of time
  that keeps every observer's quantum predictions intact, so spacetime and
  quantum mechanics are two descriptions of the same records. Every cell also
  carries a material clock, and one calibrated on a sphere of 21 million
  observers predicts every held-out clock count in the level-202 region, while
  a rate off by 0.1% fails.
  [Observers and records](paper/observers_are_all_you_need.pdf) ·
  [Spacetime and Einstein dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)
- **The Standard Model lives in every cell.** The twelve ports of each cell
  carry twelve currents that close on exactly su(3) ⊕ su(2) ⊕ u(1), the algebra
  of the strong, weak and electromagnetic forces. In the largest level-202 run,
  observers recorded 3,668,264 complete repair footprints in 68 classes and
  40,172,245 single units carrying a quark-like charge of +⅓, and a prepared
  colour pair reads +⅔ at its receiving perimeter (+0.67715 ± 0.02075 on a
  fresh meter).
  [Excitation catalogues](https://ldc.floatingpragma.ai/reciprocal-seam-particle-catalogue.html#excitation-classes) ·
  [Standard Model candidates](https://ldc.floatingpragma.ai/standard-model.html)
- **Charge you can count from the outside.** Every seam carries an electric
  flux, and every repair keeps Gauss's law. In the level-202 region, observers
  around a closed loop read −1 while a charged unit is inside and 0 once it has
  left. [Electric seams](model/candidate_laws/reciprocal_seam/SPEC.md#electric-seams)
- **Particles that hold together.** A repair leaves two single units with a
  joint weak and electric correlation. Read together with their seam, they
  give opposite signs on all three axes, a proof shows that every later
  ordinary contact preserves this. In the largest level-202 run, detectors that
  read the two units alone find opposite signs in all 784 comparisons on one
  axis and about half the time on the other two, just as the law predicts. Mass, too, has a sharp
  meaning here: the energy an excitation holds above empty space, which
  observers can weigh by a push and its recoil.
  [Particle stability experiment](model/candidate_laws/reciprocal_seam/openwave/row_04/README.md)
- **Gravity from entropy.** The records live on a two-dimensional screen. When
  the entropy of a region and the area that observers survey around it fill
  one budget, a region that gains entropy has to wrap the same volume in less
  area. Less area around the same volume is curvature,
  and ten observers turn it into Einstein's equation. Extend the simulated law
  by a mass, and two readers at different depths count the same number of
  ticks yet gather different phases, so gravity shows up as a phase per tick.
  [Gravity from records](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) ·
  [Phase per tick](https://ldc.floatingpragma.ai/evidence.html#E21)

## Current research focus

We investigate how different repair rules shape the quantum fields and
spacetime geometries that observers reconstruct from their shared records.

- **[Reciprocal Seam (v3)](model/candidate_laws/reciprocal_seam/README.md) is the active reference** described in the papers and on the project websites.
- **[Reciprocal Seam v5](model/candidate_laws/reciprocal_seam_v5/README.md) is the lead research candidate.** Each tie records a fair placement and both ends measure the electric transfer. The [v4 comparison](model/candidate_laws/reciprocal_seam_v4/README.md) tests the effect of keeping the original placement during primary repair.

The research has three goals.

1. **Finding the correct unifying repair law.** One local rule, followed by
   every observer, has to produce everything the observers record: a shared
   history, the rules of quantum measurement, the forces of the Standard Model
   and gravity. We test each repair rule against the same requirements in
   the [candidate scorecards](model/candidate_laws/CANDIDATE.md).
2. **Identifying the Standard Model particles.** Observers inside the program
   reconstruct effective quantum fields from their shared records. The task is
   to find the electron, the quarks, the photon and the rest of the Standard
   Model among the excitations of those fields, by what observers measure on
   them, such as charge, colour and spin. The
   [Standard Model table](https://ldc.floatingpragma.ai/standard-model.html)
   gives the status of each particle, and the
   [v4 table](https://ldc.floatingpragma.ai/v4/standard-model.html) its status
   in the v4 comparison.
3. **Assessing the 31 OpenWave criteria.**
   [OpenWave](https://github.com/openwave-labs/openwave) is an open-source
   physics simulator that runs candidate models of fundamental physics side by
   side. It holds every model to the same 31 criteria, each with a concrete
   test, from charge quantization and particle stability to quark confinement,
   light, gravity and cosmic acceleration. OPH has a column in its comparison
   table, scored by the OpenWave maintainers. Our
   [self-assessment](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html)
   grades every criterion on Reciprocal Seam v3 and links the experiment
   behind each grade.

Every run is public with checksums in the
[experiment atlas](https://floatingpragma.ai/experiments/reciprocal-seam.html),
and the [Large Defect Collider](https://ldc.floatingpragma.ai/), the main
simulator, replays the level-202 region and the recorded experiments.

## Try it

From the repository root, with Python 3.11 or newer:

```sh
python3 -m model                          # the law against its stored results
python3 -m model --full                   # recompute the stored complete spheres
python3 -m model evaluate                 # every candidate against the requirements
```

New experiments run in the
[Large Defect Collider](https://github.com/muellerberndt/large-defect-collider),
the main simulator of this project. Its player replays recorded experiments,
including the causal set of an observer's records, and its readers run
headless. Earlier simulators are deprecated. The archived simulation data
remain [available for download](https://floatingpragma.ai/experiments/lss202-data.html).

The [model guide](model/README.md) explains the layout, and the
[reproduction guide](REPRODUCE.md) runs the full verification suite from a
clean clone. The [Lean library](Lean/) holds the machine-checked proofs, every
computational result ships with a receipt that replays it, and predictions are
frozen before the data in the [frozen-prediction ladder](docs/FROZEN_PREDICTION_LADDER.md).

## Papers

- **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)**
  is the main paper. Cite its released version, the
  [PhilPapers record](https://philpapers.org/rec/MUEFOC).
- **[An Executable Observer](paper/executable_observer_construction.pdf)**
  specifies the reciprocal seam law and reports what its observers measure.
- **The theorem library** holds the long proofs:
  [consensus](paper/reality_as_consensus_protocol.pdf),
  [observers and records](paper/observers_are_all_you_need.pdf),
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
