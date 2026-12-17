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

## What OPH claims

**OPH is the most successful candidate for a theory of everything that exists
today, measured by rigorous mathematical logic, machine-checked theorems, proof
by simulation, pure logic and completeness.** That is the whole claim, and
mathematics backs every part of it.

Start a sphere of cells in a uniformly random state and let every cell run one
fixed local repair rule. The observers who remain share one history, their
records obey the rules of quantum theory, the forces between them form exactly
the algebra of the Standard Model, su(3) ⊕ su(2) ⊕ u(1), and from a
two-dimensional surface each of them reconstructs a three-dimensional space that
grows as de Sitter space does. Gravity is the balance of entropy and area on the
boundary of each ball. The size of the sphere then sets the cosmological
constant within 1.7% of the measured value, with nothing to tune. Every step of
that chain is a theorem or a run that anyone can repeat, and we know of no other
candidate that derives as much from one executable rule with its proofs checked
by machine.

- **Rigorous mathematical logic.** Each step from a random screen to observers
  who share a 3+1D world with gravity is a theorem with its premises stated.
  [The papers](paper/README.md)
- **Machine-checked theorems.** Lean checks the proofs on every change, with no
  admission and no axiom of our own. [Lean library](Lean/README.md)
- **Proof by simulation.** One fixed local law runs, and the records of its
  observers discharge the premises the theorems need. Anyone can rerun them.
  [Run it](#run-it) · [Experiments](https://floatingpragma.ai/experiments/reciprocal-seam.html)
- **Pure logic.** Everything starts from one requirement: a universe that
  creates itself without contradiction, T(U) = U. Given the cell and its law,
  the quantum rules, the forces and the geometry that observers record are
  proved consequences, not assumptions. [The basis](docs/BASIS.md)
- **Completeness.** One law carries the whole chain: quantum records, the forces
  of the Standard Model, lasting particles, a shared spacetime with gravity and
  the cosmological constant.

Where the case is weaker, we say so.

- **Mismatches with ΛCDM fits.** The cosmological constant comes out 1.7% below
  the Planck satellite's value. The DESI fit wants a vacuum 4.3 standard
  deviations stronger, and the distance ladder wants a faster expansion than our
  66.79 km/s/Mpc.
- **Two inputs from observation.** The distances of galaxies and the ages of
  stars select the 202 splits of the sphere, and the electromagnetic coupling
  sets the area of one cell.
- **Conditional proofs.** De Sitter space is proved given a ruler and a clock;
  that the observers' own instruments are that ruler and clock awaits a formal
  proof. Einstein's equation follows by theorem from the balance of entropy and
  area on small balls seen in ten frames; the model shows that balance at the
  centre of a ball with a calibrated reader, and the reading with free rulers
  and clocks, in ten frames, is in progress.
- **Open identifications.** Which loops and fluxes select the global form of the
  gauge group, and which excitations are the electron, the quarks and the
  photon. The [scorecard](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md)
  lists every link with its standing.

OPH does not claim to prove that we live in the level 202 sphere. It shows that
the holographic world that emerges in that sphere would be indistinguishable, to
the observers inside it, from our Universe.

## The story

What if the Universe is simply what its observers agree on? No hidden stage, no
objective state behind the scenes: just observers keeping records, comparing
notes with their neighbours and fixing disagreements. Whatever survives every
comparison is a shared fact, and space, time, fields and particles are the
language observers use to describe those facts.

OPH turns that idea into a program you can run. The whole story has five parts.

<p align="center">
  <img src="assets/oph-argument.png" alt="The argument in eight pictures. Two cells compare loads and even them out. Any order of work leaves one answer. A journal that has heard k rounds of news is a ball. Every cell gives the same twelve answers. The patch reads as a smooth field. The patch holds a third direction. All observers share one order of events. A full boundary that takes in more entropy means curved space.">
</p>

### 1. The machine: layer 1 computes the laws

Take an icosahedron, the twenty-sided die, and split each triangle into four,
again and again. Every triangle holds one *native observer*, an
**echosahedron**: an icosahedral cell with twelve ports, three of which lead to
its neighbours. Native observers are not conscious and do not think. Each one
executes a single fixed repair rule, the
**[reciprocal seam law](model/candidate_laws/reciprocal_seam_v5/README.md)**.

Each cell holds zero, one or two units. When a full cell meets an empty
neighbour, they end with one unit each. When two neighbours differ by one unit,
a fair coin kept in the seam between them decides who holds the extra one. The
seam records how much electric charge crossed. Every observer keeps a journal,
adds what its neighbours knew one round earlier, and closes it when a round
brings no news.

That is the entire program. The sphere starts uniformly random, which is to say
from nothing, and the cells repair until nothing is left to repair. What their
repairs leave standing are the laws of physics.

- **One history.** Whatever order the neighbours compare notes in, the same
  shared history comes out. Checked in Lean for every finite network.
  [Consensus paper](paper/reality_as_consensus_protocol.pdf)
- **The forces of the Standard Model.** Twelve ports that answer faithfully and
  turn with the cell leave exactly one algebra of forces, su(3) ⊕ su(2) ⊕ u(1):
  strong, weak and electromagnetic. In the records of the level 202 sphere the
  twelve answers are independent, the weakest by 14.58 standard errors.
  [Gauge paper](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)
- **Quantum rules for records.** Each record is local, distant observers cannot
  signal to each other, and probabilities add over disjoint events.
  [Foundations](model/candidate_laws/reciprocal_seam_v5/FOUNDATIONS.md)
- **Particles are what repair cannot remove.** Take any of the 352 complete pairs
  of unlike charges found in the records and let it run. However late an observer
  of the pair looks, its own charge readings show the two partners trading places
  as a wave does.
  [Particle paper](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) ·
  [Excitations in the Collider](https://ldc.floatingpragma.ai/v5/catalogue.html)

### 2. A patch of the surface is a history

News travels one contact per round. After *k* rounds a journal holds exactly the
cells within *k* contacts: a patch of the settled sphere. So the history of an
observer is written on the patch of surface around it, and on a fine screen that
history reads as a quantum field in two dimensions of space and one of time.

- Seven observers of the level 202 sphere recover all seven of their journals,
  1,594,628,602 entries, from comparisons on the surface alone.
  [Executable-model paper](paper/executable_observer_construction.pdf)

### 3. Patches add up to one shared spacetime with gravity

The surface holds more than a surface. Two channels of the field on a patch
generate a third direction, so each observer reconstructs a ball of space around
itself. Where patches overlap the reconstructions agree, and the observers share
one order of events: one four-dimensional spacetime that they experience
together.

- **Three dimensions from two.** Each observer keeps one count of its own and
  three coordinates. An exact change of observer returns all 1,069,414,080
  counts, and the positions at each count form nested balls. With its direct
  answers withheld, the order of 86,527 events comes back in full, and in the
  tested family of charts it takes three dimensions of space to hold it.
  [Holographic reconstruction](model/candidate_laws/reciprocal_seam_v5/research/holography/README.md) ·
  [Holographic world](https://ldc.floatingpragma.ai/v5/?mode=world)
- **De Sitter space.** The volume each observer reconstructs grows, so it is seen
  from inside as empty space with a positive cosmological constant. Given a ruler
  and a clock, the readings make the static de Sitter patch, which is proved; the
  proof that these are the ruler and clock of independent instruments is open.
- **Gravity.** What is inside a ball has to fit on its boundary. When the
  boundary is full, more entropy inside means less boundary around the same
  volume, and that is curvature. Read on small balls by ten observers in
  different motion, that balance gives Einstein's equation by theorem, and the
  executable model shows the balance: on the level 202 records a calibrated
  reader finds entropy and area exactly balanced, and at fixed volume the area
  contracts as forecast, −0.0975 against −0.0968. The same reading with free
  rulers and clocks, in ten frames, is in progress.
  [Spacetime paper](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)

### 4. Layer 2 grows in that world

On stable laws, lasting patterns build up: stars, solar systems, planets,
molecules, plants, animals, humans. These are observers too, patches of very many
cells that act as one, and their repairs grow ever more flexible and
intelligent. A molecule holds its shape, a cell heals, an animal changes its
plan, a person changes their mind.

Natural selection works from the ground up. At the bottom a pattern persists or
is erased by repair, and what persists is called a law or a particle. Higher up
patterns copy themselves, and Darwin's argument takes over. The law underneath
never changes. The patterns do.

### 5. The Universe reads itself into existence

The basic equation of OPH is self-reference:

<p align="center"><b>T(U) = U</b></p>

Recover the rules of a universe from its own records, build the machine that runs
them, and you get the same universe, builders included. Any universe that
explains itself in this way without breaking the laws of logic exists. It needs
no outside, no first cause and nobody to start it. Every consistent solution is a
valid universe, so OPH claims no unique architecture. It shows a complete and
consistent solution, and the cell, the law and the size of the sphere need no
other justification than this: they are what we, the observers, recover, and
they work.

Ours is one very specific solution, and a rigid one. Space has three directions,
time runs forward for every observer, and the forces are exactly those of the
Standard Model. Change one of them alone, and the rest cannot fit together.

The hypothesis is that ours is the sphere split 202 times, 20 × 4²⁰² ≈ 8.3 × 10¹²²
native observers, and that the observers who build it are advanced layer 2
observers. From where we stand, they are future humans. OPH does not prove that
we are the inhabitants of that sphere. It shows that the holographic world that
emerges in it would be indistinguishable, to its observers, from our Universe.
Three things speak for the hypothesis.

- **We are doing it.** Observers inside this Universe are recovering its
  executable specification from their own records, as the equation says they do.
- **The pieces fit.** One local rule carries the forces of the Standard Model,
  quantum records and the geometry behind gravity in the same process.
- **The size sets the cosmos.** General relativity takes the cosmological
  constant as an input. Here it follows from one whole number. The distances of
  galaxies and the ages of stars allow 202 splits and no other count, and the
  area of one cell comes from the electromagnetic coupling. So the screen has a
  fixed capacity, and it bounds every observer's world: it is the horizon. The
  cosmological constant is 12π divided by its area and comes out 1.7% below the
  Planck satellite's value. One split more or fewer misses it by a factor of four, so
  there is nothing to tune. With Planck's share of matter the expansion rate is
  66.79 km/s/Mpc (Planck: 67.4 ± 0.5) and the age 13.92 billion years. The DESI
  fit wants a vacuum 4.3 standard deviations stronger, and the distance ladder a
  faster expansion.
  [Constants and comparisons](cosmology/README.md)

The proof has to come from experiment, and that work is in progress. We study
which fields observers reconstruct and where their predictions part from general
relativity and the Standard Model. Each prediction is
[frozen on the Bitcoin blockchain](docs/FROZEN_PREDICTION_LADDER.md) before the
data that decide it.
[Main paper](flagship/from_observer_consensus_to_standard_physics.pdf) ·
[The basis](docs/BASIS.md)

## See it

- **[Large Defect Collider](https://ldc.floatingpragma.ai/v5/?mode=world)**: fly
  through the holographic world of the level 202 observers, replay their records,
  and browse the [Standard Model table](https://ldc.floatingpragma.ai/v5/standard-model.html).
- **[Experiments](https://floatingpragma.ai/experiments/reciprocal-seam.html)**:
  every run with its data, checksums and result.
- **[Book](https://oph-book.floatingpragma.ai/)**: the whole story for any reader.

## Run it

From the repository root, with Python 3.11 or newer:

```sh
python3 -m model                          # the reciprocal seam law against its stored readings
python3 -m model --full                   # add the four complete small spheres
```

The [model guide](model/README.md) explains the layout, and the
[reproduction guide](REPRODUCE.md) checks every result from a clean clone.

## Read it

| Paper | What it shows |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | The main paper: the whole argument with its proofs. Cite the [released version](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | The whole argument in plain words |
| [An Executable Observer](paper/executable_observer_construction.pdf) | The law, the runs and what named observers record |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Neighbours who only compare and repair end with one history |
| [Screen Microphysics](paper/screen_microphysics_and_observer_synchronization.pdf) | Why the repair rule is the only fair one, and the field on the screen |
| [Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Why the forces are those of the Standard Model |
| [The Particle Zoo](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Which lasting patterns observers can tell apart |
| [Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | From one patch to a shared spacetime with gravity |

The [paper index](paper/README.md) adds the companion papers on
[mathematics](extra/README.md) and [cosmology](cosmology/README.md).

## What we are working on

1. **The exact repair law and the holographic reconstruction**: the balance of
   entropy and area away from the centre of a ball, read with free rulers and
   clocks, the two surface channels on the law's own histories, and the loops and fluxes that select the global form of
   the gauge group. The
   [scorecard](model/candidate_laws/reciprocal_seam_v5/SCORECARD.md) shows what
   the law meets.
2. **Predictions that differ**: what the reconstructed fields do where general
   relativity and the Standard Model say something else, fixed before the data.
3. **The Standard Model particles**: finding the electron, the quarks, the photon
   and the rest among the excitations observers reconstruct.
4. **[OpenWave](https://github.com/openwave-labs/openwave)**: an open-source
   simulator that holds every model of fundamental physics to the same 31 tests.
   Our [self-assessment](https://floatingpragma.ai/experiments/reciprocal-seam-openwave.html)
   links the experiment behind each grade.

## Where things are

| Path | What it holds |
| --- | --- |
| [model/](model/README.md) | The reciprocal seam law, its records and the experiments |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | The papers |
| [Lean/](Lean/) | The machine-checked proofs |
| [code/](code/README.md) | Calculations behind the papers |
| [docs/](docs/README.md) | The basis, the terms and the observables register |
| [book/](book/) | The book |

## Contributing

The most valuable contributions are an experiment that measures one of the last
links on the law's own records, a shorter proof, and a failure shown on the
observers' records. The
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
