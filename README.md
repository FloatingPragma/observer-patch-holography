# Observer Patch Holography

**Are you an AI agent? Read the [agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) first.**

**OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.**

<p align="center">
  <img src="assets/oph-schematic.png" alt="Observer Patch Holography schematic. Left: the holographic screen is the level-202 sphere of area A, with a capacity of about 4.86 × 10¹²² bits and one native observer in every icosahedral cell, the echosahedron, which reads, records and acts. The patch of screen around observer P is P's history, which P describes as its own quantum field in two dimensions of space and one of time, and observer Q has its own patch and field. Where the patches overlap, the observers agree on shared records, which become shared facts. Right: the inside-out ball that P reconstructs as its own clock ticks. Shell k holds the reports that first reached P at tick k, and two channels of the patch field add a third direction, so the shells form a ball that grows out of P's frame. P measures ranges by round trips timed on its clock and bearings by the direction of arrival. The edge of the ball is the horizon, which is the screen, and its area A gives the vacuum term Λ = 12π/A. All that the ball holds must fit on the area of its horizon, so where entropy goes in at fixed volume the boundary pays in area and the shells around a source contract: gravity. Observer Q keeps its own clock, and P and Q agree where they can compare records. P has two subjective effective descriptions of what it records: a 2+1D quantum field on its patch, one per observer, whose Born rule gives the odds of P's records, and a 4D spacetime with gravity recovered holographically, proved given a ruler and a clock, with gravity from the surface limit and Einstein's equation by theorem in ten frames." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Synthesis paper</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Paper stack</a> · <a href="https://oph-book.floatingpragma.ai/">Book</a> · <a href="https://floatingpragma.ai/faq/">Reality FAQ</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Notebook</a> · <a href="https://ldc.floatingpragma.ai/">Simulator</a></b></p>

<p align="center">
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/ci.yml/badge.svg" alt="CI"></a>
<a href="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml"><img src="https://github.com/FloatingPragma/observer-patch-holography/actions/workflows/lean.yml/badge.svg" alt="Lean"></a>
</p>

## Everything starts with the closure principle

The closure principle is the basic equation of OPH, an equation of self-reference:

<p align="center"><b>T(𝔘) = R(D(𝔘)) ≅ 𝔘</b></p>

Here 𝔘 is a complete history, everything that ever happens in it, observers and
their records included. D(𝔘) is the account of its rules and size that observers
inside 𝔘 can recover from their own records, and R takes that account, has the
machine built inside 𝔘 and runs it. The sign ≅ says that the run and 𝔘 agree in
everything observers can read, and in how those readings answer to an
intervention. Informally the equation says: "I explain myself." Our hypothesis:
anything that can consistently account for its own existence exists. Every
consistent mathematical description that solves this equation is such a
universe. It needs no outside, no first cause and nobody to start it. Our
Universe reads itself into existence. It can be described as a timeless
mathematical strange loop, or as the process of answering one question: what is
a consistent self-creating universe like?

To bring itself into existence, the Universe must evolve observers who reverse
engineer its fundamental specifications and then build the substrate that it
runs on. So everything that the inhabitants of a universe can reverse engineer
is allowed to be part of its specifications. OPH does not need to prove that any
of them is unique or derived from first principles. Its mission is to prove
three things about a simple architecture that runs one fixed repair rule.

1. **No contradiction.** Its explanation harbours no logical contradiction. The
   loop closes at a fixed point that is constructed explicitly and checked by
   machine, and a theory with a model contains no contradiction.
2. **Fully closed.** The explanation needs nothing outside itself. Every part of
   the specification is something its own observers can recover from their
   records, and every element of physical reality has a counterpart in the
   theory, in the sense that
   [Einstein, Podolsky and Rosen](https://doi.org/10.1103/PhysRev.47.777) gave
   the word complete in 1935.
3. **Indistinguishable in every detail.** To the observers who inhabit it, the
   universe it creates must be indistinguishable from ours in every detail.
   Every value it gives must agree with measurement, and new predictions are
   [frozen](docs/FROZEN_PREDICTION_LADDER.md) before they are tested.

So OPH proves no uniqueness. The architecture of the simulator and its size are
designed so that one fixed rule reproduces exactly our Universe. The icosahedral
cell with twelve ports is one such design choice, and its faithful answers form
exactly the algebra of the forces of the Standard Model. The size of the sphere
is another: split 202 times, the sphere holds 20 × 4²⁰² ≈ 8.3 × 10¹²² cells and
4.86 × 10¹²² bits. An observer who lives late in the repair history of that
sphere reads a horizon 17.7 billion light-years away, and the horizon's area
sets the vacuum term 1.7% below the value of the Planck fit. With the measured
share of matter, 0.3153, the present expansion rate is 66.79 km/s/Mpc (Planck:
67.4 ± 0.5), and the ΛCDM reconstruction with these values assigns an age of
13.92 billion years (Planck: 13.8). Level 201 gives a horizon half as far and
133.6 km/s/Mpc, level 203 one twice as far and 33.4 km/s/Mpc. From these
observations we conclude that we inhabit the level 202 sphere.

## What OPH claims

**OPH is a candidate observers-first theory of everything.** It starts from the
records that observers keep and compare, not from a stage of space and time.
Observers in our Universe reverse engineer its architecture: a sphere of cells
that begins in a random state, in which every cell runs one fixed local repair
rule. The observers in that sphere share one history, their records obey the
rules of quantum theory, the forces between them form the algebra
su(3) ⊕ su(2) ⊕ u(1), and from a two-dimensional surface each of them
reconstructs a three-dimensional space bounded by a horizon.
Gravity is the balance of entropy and area on the boundary of each ball, and
the size of the sphere sets the cosmological constant with nothing to tune.

- **Rigorous mathematical logic.** Every step of that chain is a theorem with
  its premises stated. [What OPH proves](#what-oph-proves)
- **Machine-checked theorems.** Lean checks the proofs on every change, with no
  admitted step and no axiom of our own. [Lean library](Lean/README.md)
- **Proof by simulation.** The Unison family of repair laws is our leading
  candidate family. Its reference law, Unison Spindle, settles spheres by its
  own repair, its observers agree on one history, and the field they read from
  their records follows the units that move. Its control, Unison Loom, differs
  in one place: how a cell's private quantum hand turns between writes. A
  three-dimensional reconstruction with gravity is shown only conditionally,
  and holographic decoding into three dimensions is work in progress.
  [The chain on the reference law](#the-chain-on-the-reference-law)
- **Completeness.** One law has to carry the whole chain. That law has not been
  found, and the search for it is work in progress.
  [What is open](#what-is-open)

## What OPH proves

Each result below names the paper that proves it with its premises stated, and
the Lean files that check it on every change. Most of these theorems hold for
every repair law that meets their premises. The runs of the reference law
discharge some of those premises on its own records, as
[the chain on the reference law](#the-chain-on-the-reference-law) shows.

### One history from many observers

| Result | Paper | Lean |
| --- | --- | --- |
| However the cells order their repairs, every complete run ends in the same agreed state. | [Consensus paper](paper/reality_as_consensus_protocol.pdf), Theorem 4.1 | [AbstractRewriting](Lean/ObserverPatchHolography/AbstractRewriting.lean) |
| After *k* rounds a journal holds exactly the cells within *k* contacts. News moves one contact per round, and that edge is the light cone. | Consensus paper, Theorem 7.1 | [ObserverReceiptShells](Lean/Geometry/ObserverReceiptShells.lean) |
| Within *n* steps nothing more than *n* contacts away can change what a cell holds, and no action in one place sends a signal to another. | Consensus paper, Theorem 7.4 and Proposition 7.5 | [DependencyCone](Lean/ObserverPatchHolography/Locality/DependencyCone.lean), [NoSignalling](Lean/ObserverPatchHolography/Locality/NoSignalling.lean) |
| Observers who pool their journals form one observer. | Consensus paper, Corollary 7.2 | [PatchObserver](Lean/Geometry/PatchObserver.lean) |
| Separate histories fit into one order of cause and effect exactly when no chain of reads returns to its start, and the shared order is the least one. | Consensus paper, Theorem 8.2 | [ObserverProtocol](Lean/EventAlgebra/ObserverProtocol.lean) |

### Quantum theory in the records

| Result | Paper | Lean |
| --- | --- | --- |
| Chances that add up over separate records follow the Born rule, Tr(ρE), for exactly one state ρ. | [Event-algebra paper](extra/machine_checked_finite_event_algebras.pdf), Theorems 2.2 and 2.4 | [FiniteBuschGleason](Lean/EventAlgebra/FiniteBuschGleason.lean), [OperationalBornBridge](Lean/EventAlgebra/OperationalBornBridge.lean) |
| The only update that leaves every state certain of an outcome unchanged is Lüders' rule. | Event-algebra paper, Theorem 3.3 | [InstrumentSelectionByCertainStates](Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) |
| Correlations between two rooms reach the quantum bound 2√2, notebooks of commuting records stop at 2, and no operation in one room changes what the other room sees. | Event-algebra paper, Theorems 6.1 to 6.4 | [Tsirelson](Lean/EventAlgebra/Tsirelson.lean), [TsirelsonSaturation](Lean/EventAlgebra/TsirelsonSaturation.lean), [ProductSplitSeparability](Lean/EventAlgebra/ProductSplitSeparability.lean), [SlotLocalitySurface](Lean/EventAlgebra/SlotLocalitySurface.lean) |
| On a quiet screen with every contact enrolled, the readings of a patch converge to those of a field in two dimensions of space and one of time. | [Spacetime paper](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf), Theorem 4.4; [screen paper](paper/screen_microphysics_and_observer_synchronization.pdf), Theorem 7.2 | [AreaWeightedFaceStep](Lean/Screen/AreaWeightedFaceStep.lean), [FaceStepCone](Lean/Screen/FaceStepCone.lean) |

### Forces and matter

| Result | Paper | Lean |
| --- | --- | --- |
| Twelve ports that answer faithfully and turn with the cell give exactly the algebra u(1) ⊕ su(2) ⊕ su(3) of the electromagnetic, weak and strong forces. | [Gauge paper](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf), Theorem 4.2 | [A5OPH](Lean/Screen/A5OPH.lean), [A5Commutant](Lean/Screen/A5Commutant.lean) |
| The pulses at the ports generate the group S(U(3) × U(2)) = (SU(3) × SU(2) × U(1))/Z₆, and every colour-neutral pattern carries a whole-number charge. | Gauge paper, Proposition 6.1 and Theorem 6.2 | [Z6Descent](Lean/Screen/Z6Descent.lean) |
| Anomaly freedom picks one generation among the patterns of a cell and fixes its hypercharges up to one common factor. | Gauge paper, Proposition 8.2 and Theorem 8.3 | [ExteriorSelection](Lean/Screen/ExteriorSelection.lean) |
| A strict repair removes an empty cell and a double together, so an excess of one kind is never removed. | Screen paper, Proposition 3.4 and Corollary 3.5 | [DirectedSeamRepair](Lean/ObserverPatchHolography/DirectedSeamRepair.lean) |

### Space and time

| Result | Paper | Lean |
| --- | --- | --- |
| Repair on the twelve-port cell leaves three slow directions, and the recorded order of events needs at least three dimensions of space. | Screen paper, Theorem 9.11; spacetime paper, Proposition 3.3 | [PortGramRepairBand](Lean/Screen/PortGramRepairBand.lean) |
| One event comes before another exactly when its journal is contained in the other's. Counting recorded events measures four-volume, and clocks that count events read proper time. | Spacetime paper, Theorems 3.4 and 3.9, Proposition 3.6 | [SourceNetLayeredOrder](Lean/Geometry/SourceNetLayeredOrder.lean), [FlatDiamondNormalization](Lean/Geometry/FlatDiamondNormalization.lean), [SourceCountClock](Lean/Time/SourceCountClock.lean) |
| The sixty rotations of the cell and the boosts along one direction select the light cone, and the maps of the sky that keep circles act as the Lorentz group. | Spacetime paper, Theorem 3.11 and Proposition 3.12 | [CelestialSoldering](Lean/Geometry/CelestialSoldering.lean) |
| Two descriptions that agree on which events an observer can join and on every observer's clock have one metric. | Spacetime paper, Theorem 3.13 | proof in the paper |
| The field on a patch and its slope supply a third direction, and together they hold the whole field of the ball around the observer. One of them alone does not. | Spacetime paper, Theorems 4.7 and 4.8 | proof in the paper |
| In the vacuum case, given a ruler and a clock, the observer's ball is a static patch of de Sitter space, and three surveys at rest fix it among all round metrics at rest. | Spacetime paper, Theorems 5.6 and 5.8 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean) |
| With the screen as the horizon a late observer reads, its area fixes the vacuum term, Λ = 12π/A, and a screen with a fixed number of cells gives w = −1. | [Vacuum paper](cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), Theorems 6.1 and 6.3 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), [FixedCapacityWLaw](Lean/ObserverPatchHolography/EinsteinBranch/FixedCapacityWLaw.lean) |

### Gravity

| Result | Paper | Lean |
| --- | --- | --- |
| When the entropy of a ball and the area of its boundary fill one budget at fixed volume, their first changes cancel, so a ball that gains entropy has less boundary area. | Spacetime paper, Theorems 7.1 and 7.2 | [Entropy](Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), [NestedVolumes](Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean), [StationarityReadout](Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) |
| Ten observers in different motion through one event whose small balls are full obtain Einstein's equation with stated errors, and the same balance on light rays in nine directions gives it as well. | Spacetime paper, Theorems 8.4, 8.7 and 9.1 | [QuantitativeSmallBall](Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), [SmallBall](Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean), [Tensor](Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean) |
| Where Einstein's equation holds, released bodies fall towards energy, clocks near a source run slow, echoes return late and light bends by 4GM/(c²b). | Spacetime paper, Propositions 10.2 and 10.3 | [StaticMassFlux](Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) |
| When a full boundary counts every record and an inventory of luminous matter counts only part of them, the omitted part enters Einstein's equation as a source at the ordinary strength: extra gravity with no added particle. | Spacetime paper, Corollary 10.6; [dark-matter paper](cosmology/oph_dark_matter_paper.pdf), Theorem 5.3 | [SharedRecordGravity](Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean), [DarkSector](Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean) |

### The electromagnetic coupling

| Result | Paper | Lean |
| --- | --- | --- |
| For each declared map to the electromagnetic coupling, self-consistency has exactly one fixed point, and that fixed point sets the area of one cell. | [Fine-structure paper](extra/fine_structure_constant_derivation.pdf), Theorem 3 | proof in the paper |

## The story

What if the Universe is simply what its observers agree on? No hidden stage, no
objective state behind the scenes: just observers keeping records, comparing
notes with their neighbours and fixing disagreements. Whatever survives every
comparison is a shared fact, and space, time, fields and particles are the
language observers use to describe those facts.

Stand in a field and you see a flat Earth. It is the natural view from the
ground, and a flat map serves well for a walk across town. It also makes puzzles:
ships vanish hull first, and noon comes at different hours in different towns.
Seen from orbit, each puzzle has a plain reason. Physics carries a picture of the
same kind: space and time come first, as a stage, and the world has one state
whether or not anyone records it. The famous puzzles of physics come from that
picture. Turn it around, observers and their records first, and each puzzle
below gets a plain reason, and the reason is a theorem or a run. General
relativity and quantum field theory stay right, as the descriptions that
observers make of their records.

OPH turns that idea into a program you can run. The whole story has five parts.

<p align="center">
  <img src="assets/oph-argument.png" alt="The argument in eight pictures. Two cells compare loads and even them out. Any order of work leaves one answer. A journal that has heard k rounds of news is a ball. Every cell gives the same twelve answers. The patch reads as a smooth field. The patch holds a third direction. All observers share one order of events. A full boundary that takes in more entropy means curved space.">
</p>

### 1. The machine: layer 1 computes the laws

Take an icosahedron, the twenty-sided die, and split each triangle into four,
again and again. Every triangle holds one *native observer*, an
**echosahedron**: an icosahedral cell with twelve ports, three of which lead to
its neighbours. Native observers are not conscious and do not think. Each one
executes a single fixed repair rule. The reference rule is the
**[Unison Spindle law](model/candidate_laws/unison_spindle/README.md)**.

Each cell holds zero, one or two units and a private hand, a quantum register
with five levels in a group of three and a group of two. Each seam
between two cells carries a link, a turn in the group of the Standard Model
forces, together with an electric field. At each seam the two cells take two
noisy readings of the same component of that field. They even out their units,
and when an odd unit is left over, the cell with the higher reading keeps it.
The gap between the two readings is pure noise, so every allocation is a fair
coin, while their mean measures the field. The unit that moves kicks the field,
so the comparisons that share out the units also carry waves across the screen.
The readings turn the hands, a hand travels with a unit through the link, and a
cell whose load changed reads its hand once and writes down the sign. Every
cell writes one version of its journal per round, adds what its neighbours knew
one round earlier, and seals the journal once the last news has arrived.

Between writes every hand turns freely, and that turn is the one difference
between the reference law and its control. In the Spindle law the whole hand
turns, at two rates whose ratio is (3 + √5)/2, the ratio of the gaps of a ring
of five. In its control, the
**[Unison Loom law](model/candidate_laws/unison_loom/README.md)**, only the
group of two turns, by one phase. So each Spindle sign carries two frequencies,
which makes whole extra turns of a cell's clock detectable; a Loom sign cannot
show them. Everything else is shared: on the same opening the two laws write
the same loads and field readings, and only the signs and the journal entries
that hold them differ.

That is the entire program. The sphere starts from random draws, which is to say
from nothing, and the cells repair until no empty cell and no full cell exist
together.
What their repairs leave standing are the laws of physics.

- **One history, and no true state of rest.** Whatever order the neighbours
  compare notes in, the same shared history comes out. No record holds a master
  schedule, and nothing marks who is really at rest.
  [Proof](#one-history-from-many-observers)
- **The forces of the Standard Model.** Their algebra, su(3) ⊕ su(2) ⊕ u(1), is
  that of the faithful answers of the twelve ports. [Proof](#forces-and-matter)
- **One outcome, and nothing collapses.** A measurement has one outcome because
  it writes a record. Before that an observer holds expectations, which obey the
  rules that Gleason, Busch and Lüders found. The quantum state is a reader's
  bookkeeping, and nothing physical jumps.
  [Proof](#quantum-theory-in-the-records)
- **Particles are what repair cannot remove.** Repair cancels empty and full
  cells in pairs. Where one kind is in excess, the excess stays.
  [Proof](#forces-and-matter)

### 2. A patch of the surface is a history

An observer learns about the world only from news, and news crosses one contact
per round. So the history of an observer is written on the patch of surface
around it, and the edge of that patch, which grows at the same pace whatever the
news says, is the light cone: nothing outruns light. On a fine screen that
history reads as a quantum field in two dimensions of space and one of time.
[Proof](#one-history-from-many-observers) ·
[Field](#quantum-theory-in-the-records)

### 3. Patches add up to one shared spacetime with gravity

The surface holds more than a surface. Two channels of the field on a patch
generate a third direction, so each observer reconstructs a ball of space around
itself. Where patches overlap the reconstructions agree, and the observers share
one order of events: one four-dimensional spacetime that they experience
together. [Proof](#space-and-time)

- **One order of cause and effect.** Observers may disagree about what happened
  at the same time, and all agree on what caused what. A cause is a record that
  was read, and records are compared until they agree, so every observer ends
  with the same order of events; simultaneity is a choice of chart. Lamport saw
  this order in networks of computers, and Gorard in the Wolfram model.
  [Proof](#one-history-from-many-observers)
- **The horizon and the vacuum.** Why does empty space act as if it held a
  small positive energy? Each observer's ball grows as news arrives, and the
  finite screen bounds it with a horizon, the horizon that Gibbons and Hawking
  described. The area of that horizon sets the energy, Λ = 12π/A. Where the
  ball holds no matter, a ruler and a clock give the static de Sitter patch:
  the vacuum case, and one comparison among the descriptions observers fit.
  [Proof](#space-and-time)
- **A late observer's sky.** An observer who lives late in the repair history
  measures a microwave background, its acoustic peaks, and the distances and
  redshifts of galaxies. Repairs before that observer emerged left traces in
  those records, and the records say which earlier events they depend on. A
  cosmological history such as ΛCDM is the observer's reconstruction of these
  readings, never the past of a container: no global clock turns the order of
  repairs into cosmic time. [Cosmology](cosmology/README.md)
- **Gravity.** Why does matter bend space? What is inside a ball has to fit on
  its boundary. When the boundary is full, more entropy inside means less
  boundary around the same volume, and that is curvature. Jacobson derived
  Einstein's equation from such a balance; here the boundary is full because
  inside and outside share one finite stock of records. [Proof](#gravity)
- **Extra gravity with no added particle.** Stars at the edges of galaxies move
  too fast for the matter that shines. A survey region by region leaves out what
  the regions share in their records, and a full boundary counts every record, so
  the shared part pulls at the ordinary strength. With two supplied rules and one
  fitted constant, held-out spirals come out typically within a factor of 1.4;
  six slow dwarfs turn about twice too fast, light far out bends too little, ten
  of 115 galaxies admit no common constant, and a flat expansion asks for at
  least 1.28 times the baryons.
  [Dark-matter paper](cosmology/oph_dark_matter_paper.pdf)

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

This is the
[closure principle](#everything-starts-with-the-closure-principle)
at work. Recover the rules of a universe from its own records, build the machine
that runs them, and you get the same universe, builders included.

Ours is one very specific solution, and a rigid one. Space has three directions,
time runs forward for every observer, and the forces are exactly those of the
Standard Model. Change one of them alone, and the rest cannot fit together.

The hypothesis is that ours is the level 202 sphere, and that the observers who
build it are advanced layer 2 observers. From where we stand, they are future
humans. Three things speak for the hypothesis.

- **We are doing it.** Observers inside this Universe are recovering its
  executable specification from their own records, as the equation says they do.
- **The pieces fit.** Quantum theory and gravity resist being joined while
  fields live on a stage and gravity is the stage moving. Here the field on a
  patch and the geometry of the ball are two readings of the same records, so
  they fit by construction
  ([spacetime paper, Proposition 4.12](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)).
- **The size sets the cosmos.** General relativity takes the cosmological
  constant as an input. Here the screen has a fixed capacity, set by its 202
  splits and by the area of one cell, which the electromagnetic coupling fixes as
  a fixed point that self-consistency forces. That capacity bounds every
  observer's world: it is the horizon, and the cosmological constant is 12π
  divided by its area. It is tiny because the screen is large, and one split more
  or fewer misses it by a factor of four, so there is nothing to tune.
  [Constants and comparisons](cosmology/README.md)

The proof has to come from experiment, and that work is in progress. We study
which fields observers reconstruct and where their predictions part from general
relativity and the Standard Model. Each prediction is
[frozen on the Bitcoin blockchain](docs/FROZEN_PREDICTION_LADDER.md) before the
data that decide it.
[Main paper](flagship/from_observer_consensus_to_standard_physics.pdf) ·
[The basis](docs/BASIS.md)

## See it

- **[Large Defect Collider](https://ldc.floatingpragma.ai/)**: the Unison
  Spindle law and its control in your browser, with replays of settled spheres
  and what their observers record.
- **[Experiments](https://floatingpragma.ai/experiments/)**: every settled
  sphere with its data and checksums.
- **[Book](https://oph-book.floatingpragma.ai/)**: the whole story for any reader.

## Run it

From the repository root, with Python 3.11 or newer, NumPy and SciPy:

```sh
python3 -m model          # settle the eight archived Spindle spheres again with the full law and check every record of their history
python3 -m model --full   # add the eight fresh spheres of the confirmation cohort
```

The [model guide](model/README.md) explains the layout, and the
[reproduction guide](REPRODUCE.md) checks every result from a clean clone.

## Read it

| Paper | What it shows |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | The main paper: the whole argument with its proofs. Cite the [released version](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | The whole argument in plain words |
| [An Executable Observer](paper/executable_observer_construction.pdf) | The Unison Spindle law, its runs and what named observers record |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Neighbours who only compare and repair end with one history |
| [Screen Microphysics](paper/screen_microphysics_and_observer_synchronization.pdf) | Why the repair rule is the only fair one, and the field on the screen |
| [Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Why the forces are those of the Standard Model |
| [The Particle Zoo](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Which lasting patterns observers can tell apart |
| [Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | From one patch to a shared spacetime with gravity |

The [paper index](paper/README.md) adds the companion papers on
[mathematics](extra/README.md) and [cosmology](cosmology/README.md).

## What we are working on

**Anyone can join the search for the repair law. We welcome pull requests that add interesting new laws.** You can start with one idea, a laptop and a sphere of 20 observers.

Imagine two neighbours have three units between them. They can agree on who gets the spare. What does each remember? Can that memory change the next encounter in a way a third observer can predict? This is a small experiment anyone can try.

We use **repair law** for the whole rule. Describe two parts separately. The **interaction** says what neighbours compare and exchange. The **memory rule** says what each observer can read, keep, pass on or reset, and how it affects later comparisons. One operation may do both.

~~~sh
python -m model run unison_spindle --observer 0
python -m model run model/executable_model/example.py --observer 0
~~~

[Copy the editable example](model/executable_model/RUN.md#change-one-thing), change one part and compare what the same observer records. To [propose a law](model/executable_model/RUN.md#share-a-result), add it under [model/candidate_laws/](model/candidate_laws/README.md) with a short explanation, a command and a comparison others can reproduce. A law that isolates one effect is worth sharing. So is evidence that one of our [working criteria](model/candidate_laws/REQUIREMENTS.md) asks the wrong question.

Our goal is one simple law whose observers recover a growing 3+1D world with gravity and the measured particle spectrum from their own records. They might do so directly or through holography. We also compare their predictions with the 31 [OpenWave](https://github.com/openwave-labs/openwave) readings. The runner reports observations without scoring them.

[Unison Spindle](model/candidate_laws/unison_spindle/README.md) is the reference law and [Unison Loom](model/candidate_laws/unison_loom/README.md) is its control. No law has established the whole chain.

### The chain on the reference law

Each step pairs a theorem from [What OPH proves](#what-oph-proves) with what the
records of the Spindle law show for its premise. Every reading is computed from
packets that named cells received on spheres that the law's own repair settled.
No reading opens the simulator's internal state, and calculations on the law
are marked as calculations.

| Step | Theorem | What the records of the Spindle law show | Standing |
| --- | --- | --- | --- |
| One history | Any order of repairs ends in the same agreed state. | Every pass is computed under an early and a late legal order with identical results, and the first and the last cell of every sphere rebuild the same history. | Discharged |
| Settlement | A strict repair removes an empty cell and a double together. | Every sphere settles by the law's own repair, and a checker confirms each strict repair. | Discharged |
| Light cone | News moves one contact per round. | Each version arrives one contact per version after it was written. On a sphere of 320 cells, cells 0 and 319 hold each other's last packets 13 versions after the last repair, the number of contacts between them. | Discharged as the order of journals |
| Causal order | Separate histories fit into one order exactly when no chain of reads returns to its start. | The first and the last cell agree on the order of service, the two ends of every transfer and the records each write imports. | Discharged, as order without elapsed time |
| Fair coin | Four plain requirements leave one fair repair rule. | Both cells read the same field component with equal, independent noise, and the gap decides the spare unit. | Built into the law |
| Forces | Twelve faithful ports give su(3) ⊕ su(2) ⊕ u(1). | A calculation on the hand gives the twelve-dimensional algebra. The link field follows each transfer, with gain 1.152 where the law predicts one, and keeps the Gauss balance, with gain 0.996 ± 0.008. | Built into the declared code. The global form of the group is open, and the field never acts back on the units |
| Born rule | Additive chances follow Tr(ρE). | The hand is read by a sharp projector with Born odds. | Built into the instrument |
| Field on a patch | A quiet, fully enrolled patch reads as a 2+1D field. | On sixteen settled histories, with each receiver's write count as its modular clock, a Klein–Gordon field on the two lowest angular bands predicts 24,888 withheld readings within their noise ([test](model/candidate_laws/unison_spindle/CENTRED.md)). A classical field fits as well, and the third band fails. | Conditional |
| Clock | Clocks that count events read proper time, and two exact fringes fix a common elapsed time. | The [transported hand](model/candidate_laws/unison_spindle/wall_clock/README.md) favours the incoming reset count over the receiver's wait. A continuous reading depends on the orientation of the ports between writes. With the fractional turn free, 55 extra turns fit the original four spheres together. | Open |
| Third direction | Two channels of the patch field supply a third direction. | Cell 0 can continue its incoming reports into a regular field in a ball, and the loop reports resolve three angular directions on three of four spheres. A field on a curved surface can carry the same signal. | Conditional. Holographic decoding into three dimensions is work in progress |
| Vacuum case | Given a ruler and a clock, an empty ball is a static de Sitter patch. | The records select neither a static patch nor expansion: all appointments fit a supplied chart that expands, holds steady or contracts. | Ruler and clock open |
| Gravity | Entropy and area fill one budget at fixed volume, and ten frames give Einstein's equation. | The two-band readings admit a [local 3+1D geometry](model/candidate_laws/unison_spindle/wall_balance/README.md) with a supplied scalar source and Einstein equation. They predict a [directional area difference](model/candidate_laws/unison_spindle/wall_balance/MOVING.md) under those assumptions. Independent areas, coupling and entropy balance remain open. | Open |
| Horizon | With the screen as the horizon, Λ = 12π/A. | The theorem uses Level 202 as its premise, and no record of this law at Level 202 enters it. | Theorem with declared premises |
| Extra gravity | Omitted shared records act as a source at the ordinary strength. | No record of this law reads it. | Open |
| Coupling | One fixed point for each declared map to the electromagnetic coupling. | Independent of the runs. | Theorem with a declared map |

[The Spindle law and its evidence](model/candidate_laws/unison_spindle/README.md) ·
[Clock](model/candidate_laws/unison_spindle/CLOCK.md) ·
[Field](model/candidate_laws/unison_spindle/RECIPROCAL.md) ·
[Directions](model/candidate_laws/unison_spindle/SPREAD.md) ·
[Data and checksums](https://floatingpragma.ai/experiments/lss202-data.html#data-spindle)

**What the control shows.** Spindle and Loom share every record that does not
involve the hand. On the same opening their loads, field readings and loop
reports agree byte for byte, so a Loom result on those records holds for
Spindle as well. A result that uses the signs is computed again on Spindle's
signs. A single Loom sign carries one relative phase and cannot show extra
whole turns of a cell's clock.

### What is open

- **Pieces of the rule.** The law declares the five-level hand and its
  detector, the axis and the two rates of the free turn, the instrument
  precision, the charge direction, the action of the field and its opening,
  full enrolment and the reference of its modular clock. Choosing these pieces
  is a design decision, and other choices are possible. One Planck time per
  record and the action unit are conventions of units.
- **The clock.** Signs alone never close the count of whole turns: 832,040
  extra turns per write change any decision based on signs by at most 0.513
  percentage points. Which reference and which relation tie the hand to a
  physical clock is open.
- **Quantum or classical.** On these readings a classical Gaussian description
  gives the same joint odds as the quantum field, and the quantum action is
  supplied. A non-Gaussian readout, or a Bell test with settings chosen
  independently on each side, would separate the two.
- **The third direction.** The reconstruction from two channels, the field and
  its slope, is not established on this law. The continuation of the incoming
  reports is conditional, and a flat geometry fits. Physical depth, light
  travel time and a dimension independent of the chosen continuation are open.
- **Range and expansion.** A ruler, the clock rate of a resting reflector or the
  fall of a released probe would tell a static patch from expansion and from
  flat space. None has been read on this law.
- **Forces and matter.** The link field carries the hands and follows the
  transfers, and it never acts back on the units: every allocation is a fair
  coin. Free motion of matter and the global form of the gauge group are open.
- **Gravity.** No observer has read the areas at fixed volume, the clocks and
  the ten frames that turn the budget of entropy and area into Einstein's
  equation.
- **The particle spectrum.** Among the records of the reference law we do not
  detect the measured particle spectrum. Which excitations would be the
  electron, the quarks and the photon is open.
- **Comparisons with ΛCDM fits.** The vacuum term comes out 1.7% below the value
  of the Planck fit. The DESI fit wants a vacuum 4.3 standard deviations
  stronger, and the distance ladder wants a faster present expansion than our
  66.79 km/s/Mpc. Each fit is an effective reconstruction with its own
  assumptions.

The [Spindle law](model/candidate_laws/unison_spindle/README.md) gives every
result with its test design, and the [basis](docs/BASIS.md#open-premises) lists
the open premises of the theorems. Next come new and modified laws that close
these links, predictions where the reconstructed fields part from general
relativity and the Standard Model, fixed before the data, and the search for the
measured particles among the excitations that observers of a law reconstruct.

## Where things are

| Path | What it holds |
| --- | --- |
| [model/](model/README.md) | The Unison Spindle law and its control, their records and experiments, and the other laws under investigation |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | The papers |
| [Lean/](Lean/) | The machine-checked proofs |
| [code/](code/README.md) | Calculations behind the papers |
| [docs/](docs/README.md) | The basis, the terms and the observables register |
| [book/](book/) | The book |

## Contributing

[Try your own repair law](model/executable_model/RUN.md) or check a prediction on an existing set of records. We welcome new laws, shorter proofs, independent replications and counterexamples. The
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
