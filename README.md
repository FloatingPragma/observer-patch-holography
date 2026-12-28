# Observer Patch Holography

**Are you an AI agent? Read the [agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) first.**

**OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.**

Can the same rule that settles a disagreement between two neighbours also
predict what an astronomer sees in the microwave sky?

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

Consider one design choice. Split the sphere 202 times and it holds
20 × 4²⁰² ≈ 8.3 × 10¹²² cells and about 4.86 × 10¹²² bits. If the screen
is the observer’s horizon, the calibrated cell area gives a horizon radius of
17.7 billion light-years. One fewer split halves it. One more doubles it.
With the measured matter fraction of 0.3153, the corresponding ΛCDM fit gives
an expansion rate of 66.79 km/s/Mpc and an age of 13.92 billion years.
[The comparisons](docs/EMPIRICAL_STATUS.md#the-cosmos-from-the-size-of-the-screen)
show why we study level 202 and where it conflicts with other measurements.

## What OPH claims

**One local rule must account for everything the observers can measure.**
Start a sphere of cells at random. Each cell compares records with its
neighbours and applies the same repair rule. Could observers inside that
process recover the physics of our Universe? Finding that rule, the unifying
repair law with which observers reconstruct exactly our Universe, is the main
goal of the project. The reference candidate is
[level-indexed repair](paper/executable_observer_construction.pdf), one local
rule that runs unchanged on the sphere of every size.

The [eight core papers](paper/README.md) trace how observers can agree on a
history, assign quantum probabilities and reconstruct space and time. Under
their stated conditions, the [theorems](#what-oph-proves) recover the gauge
algebra of the Standard Model and Einstein’s equation. You can inspect the
assumptions in the [machine-checked proofs](Lean/README.md), and the
[executable-model paper](paper/executable_observer_construction.pdf) says which
ones the simulated observers can establish and which pieces are supplied.

**Try to break the shared history.** On complete spheres of up to 20,480 cells
the repair law settles, and with a fixed priority every order of independent
work ends with the same stocks, the same count of payments through every gateway and the same records.
Every observer reconstructs its part of one order of events from its own
records, and observers who compare records agree on it. A curved spacetime
with three space dimensions and one time dimension fits that order, and so do
other geometries. Every settled sphere is
[public with its data](https://floatingpragma.ai/experiments/), and the
[simulator](https://ldc.floatingpragma.ai/) replays the histories in a browser.

**Test a prediction against the sky.** How does the strength of primordial
fluctuations change with scale? One [timestamped prediction](docs/FROZEN_PREDICTION_LADDER.md#fz-15)
fixes the spectral index at **nₛ ≈ 0.9660215**. It uses earlier data for
calibration and assumes a particular loss of correlation with scale. If the
first eligible Simons Observatory and Planck analysis excludes that value
from its 99.73% credible interval, that branch fails. The test allows no
substitute value or later release.

## What OPH proves

Each result below names its paper and, where available, the Lean files
that check the proof. Most of these theorems hold for
every repair law that meets their premises. The records of the repair law
discharge some of those premises, as the
[executable-model paper](paper/executable_observer_construction.pdf) records premise by premise.
The [repair-law requirements](model/candidate_laws/REQUIREMENTS.md) link the exact paper arguments and Lean inputs
that a law must establish on its settled observer records, including those for quantum measurement and fields.

### One history from many observers

| Result | Paper | Lean |
| --- | --- | --- |
| However the cells order their repairs, every complete run ends in the same agreed state. | [Consensus paper](paper/reality_as_consensus_protocol.pdf), Theorem 4.1 | [AbstractRewriting](Lean/ObserverPatchHolography/AbstractRewriting.lean) |
| After *k* rounds a journal holds exactly the cells within *k* contacts. News moves one contact per round, and that edge is the light cone. | Consensus paper, Theorem 7.1 | [ObserverReceiptShells](Lean/Geometry/ObserverReceiptShells.lean) |
| Within *n* steps nothing more than *n* contacts away can change what a cell holds. A local action preserves the record marginal on a disjoint subsystem. | Consensus paper, Theorem 7.4 and Proposition 7.5 | [DependencyCone](Lean/ObserverPatchHolography/Locality/DependencyCone.lean), [NoSignalling](Lean/ObserverPatchHolography/Locality/NoSignalling.lean) |
| Observers who pool their journals form one observer. | Consensus paper, Corollary 7.2 | [PatchObserver](Lean/Geometry/PatchObserver.lean) |
| Separate histories fit into one order of cause and effect exactly when no chain of reads returns to its start, and the shared order is the least one. | Consensus paper, Theorem 8.2 | [ObserverProtocol](Lean/EventAlgebra/ObserverProtocol.lean) |

### Quantum theory in the records

| Result | Paper | Lean |
| --- | --- | --- |
| A normalized probability assignment that gives equal effects equal weight and adds over all allowed effect sums on the full finite-dimensional effect algebra has the Born form Tr(ρE) for a unique state ρ. | [Event-algebra paper](extra/machine_checked_finite_event_algebras.pdf), Theorems 2.2 and 2.4 | [FiniteBuschGleason](Lean/EventAlgebra/FiniteBuschGleason.lean), [OperationalBornBridge](Lean/EventAlgebra/OperationalBornBridge.lean) |
| Among Kraus operations with a given sharp effect, preserving every input certain of that outcome selects the Lüders update. | Event-algebra paper, Theorem 3.3 | [InstrumentSelectionByCertainStates](Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) |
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
| When the entropy of a ball and the area of its boundary fill one budget at fixed volume, their first changes cancel, so a ball that gains entropy has less boundary area. | Spacetime paper, Theorems 7.1 and 7.3 | [Entropy](Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), [NestedVolumes](Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean), [StationarityReadout](Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) |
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
  <img src="assets/oph-argument.png" alt="The argument in eight pictures. A cell that holds more than one unit pays one to the neighbour its hand shows and hands over every record it holds, and the payments end. Any order of work leaves one answer. A journal that has heard k rounds of news is a ball. Every cell gives the same twelve answers. The patch reads as a smooth field. The patch holds a third direction. All observers share one order of events. A full boundary that takes in more entropy means curved space.">
</p>

### 1. The machine: layer 1 computes the laws

Take an icosahedron, the twenty-sided die, and split each triangle into four,
again and again. Every triangle holds one *native observer*, an
**echosahedron**: an icosahedral cell with twelve ports, three of which lead to
its neighbours. Native observers are not conscious and do not think. Each one
executes the same fixed rule, the repair law. Its reference candidate is
called level-indexed repair, because the same rule runs unchanged on the sphere
of every size.

Each cell holds a few units, a hand that points at one of its three
neighbours, and a journal. A cell that holds more than one unit pays one to the
neighbour its hand shows, moves the hand on to the next neighbour and hands
over every record it holds with the unit. The payer writes a debit and the
receiver a credit, and no record is ever revised. Every credit also turns the
receiver's clock hand.

That is the entire program. The sphere starts from an opening that grants
units and names the cells that keep what they receive, and the payments end by
themselves. The tests run on complete spheres of 20 to 20,480 cells and on
regions of the level 202 sphere.

- **One history in every order of work.** With a fixed priority among
  payments that arrive together, every order of independent work ends with the
  same stocks, the same count of payments through every gateway and the same
  records. The opening and that priority are supplied.
  [Proof](#one-history-from-many-observers)
- **The forces of the Standard Model.** Their algebra, su(3) ⊕ su(2) ⊕ u(1), is
  that of the faithful answers of the twelve ports. The makers install that
  response, and it passes the theorem's tests. An ordinary payment records its
  gateway and applies no response. [Proof](#forces-and-matter)
- **Clicks and their odds.** A detector mounted on a cell writes its own
  arrivals, and two readers recover one coincidence after the sphere settles.
  The odds of a click and the update after a measurement are supplied, so the
  full quantum rule is open on the law. [Proof](#quantum-theory-in-the-records)
- **A causal set and a curved spacetime.** A debit and its credit name one
  contact, and every record names the records it rests on. Together they form
  one causal order, the starting object of causal set theory, and every
  observer reconstructs its part of it from its own book. Several geometries
  fit the tested records, a curved spacetime with three space dimensions and
  one time dimension among them, and a tick has no duration in seconds.
  [Executable-model paper](paper/executable_observer_construction.pdf)
- **A field of flows.** At every cell the credits less the debits equal the
  change of its stock, so an observer's records admit a field of whole-number
  flows with a local balance. A quantum field that propagates is open.
  [Fields](#quantum-theory-in-the-records)
- **Particles are what observers can follow.** A particle is a lasting pattern
  that observers can track as it moves and interacts. One extra unit at the
  opening travels as one unbranched chain of extra payments, and two sets of
  readers with no common cell follow one shortage through thirty detections.
  Identity through a meeting, a lifetime and a calibrated energy are open.
  [Runs](https://floatingpragma.ai/experiments/)

**The sketch.** The late observers that the papers compare with us read
calibrated instruments, from the odds of a click to a redshift. A second form of the law, the sketch, supplies every instrument
response they need to recover standard physics, so its readings on the level
202 sphere equal ours by construction wherever a supplied piece carries them.
The supplied pieces are removed one at a time. A piece goes when records of the
rule predict the reading it supplied, under a control that could have failed.

**Where the ideas connect.** The order of the records is a causal set in the
sense of Bombelli, Lee, Meyer and Sorkin. The payment rule is a rotor router,
an abelian network in the sense of Bond and Levine and a relative of the
sandpile of Bak, Tang and Wiesenfeld, where every order of work gives the same
final counts, as Dhar showed for the sandpile. One history from every order of
work is Newman's lemma, the same property that gives causal invariance in the
Wolfram model.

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

To describe our Universe, a solution has to give observers three directions
of space, a forward direction of time and the forces of the Standard Model.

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

**One law has to pass every test together.** Its observers must recover the
measured particle spectrum and gravity from the same records. A reproducible
contradiction with a necessary prediction [rules out that law](docs/BASIS.md#what-would-refute-this).
We [publish the numbers and rejection rules](docs/FROZEN_PREDICTION_LADDER.md)
before the observations that decide each test.
[Main paper](flagship/from_observer_consensus_to_standard_physics.pdf) ·
[The basis](docs/BASIS.md)

## See it

- **[Large Defect Collider](https://ldc.floatingpragma.ai/)**: run the repair
  law in your browser, replay the settled spheres that the papers cite and read
  what a named observer records in its own book.
- **[Experiments](https://floatingpragma.ai/experiments/)**: every settled
  sphere with its data and checksums, by download and through an API.
- **[Book](https://oph-book.floatingpragma.ai/)**: the whole story for any reader.

## Run it

Every run of the repair law that the papers cite can be
[downloaded](https://floatingpragma.ai/experiments/) with its checksums. The
[model guide](model/README.md) shows how to replay the earlier candidate laws
or try a different one. The [reproduction guide](REPRODUCE.md) covers a clean
checkout.

## Read it

| Paper | What it shows |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | The main paper: the whole argument with its proofs. Cite the [released version](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | The whole argument in plain words |
| [An Executable Observer](paper/executable_observer_construction.pdf) | The repair law, its runs and what named observers record |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Neighbours who only compare and repair end with one history |
| [Screen Microphysics](paper/screen_microphysics_and_observer_synchronization.pdf) | The twelve-port cell, the one fair rule for evening out a load, and a declared step that observers read as a field |
| [Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Why the forces are those of the Standard Model |
| [The Particle Zoo](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Which lasting patterns observers can tell apart |
| [Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | From one patch to a shared spacetime with gravity |

The [paper index](paper/README.md) adds the companion papers on
[mathematics](extra/README.md) and [cosmology](cosmology/README.md).

## What we are working on

**We are looking for the final repair law.** The main goal of the project is
the unifying repair law with which observers reconstruct exactly our Universe.
It has to give quantum measurement, gauge symmetry, relativistic 3+1D geometry
and Einstein gravity together. The reference candidate is level-indexed
repair. On it, observers agree on one history and one causal order, every
observer has a clock in its credits, and several geometries fit the tested
records, a curved 3+1D spacetime among them. The opening, the priority among
payments that arrive together, the clock weights and the twelve-port response
are supplied, and the sketch supplies the instrument responses of late
observers and removes them one at a time. Open on the law: click odds that no
supplied piece fixes, questions that do not commute, a port response on records
that observers follow, a sideways range with an independently calibrated clock,
and a region at its entropy ceiling at fixed volume. The
[requirements](model/candidate_laws/REQUIREMENTS.md) list what a law has to
establish. Once those derivations close, the next stage is to check all 31
OpenWave criteria.

[Read the repair law, its runs and its supplied pieces](paper/executable_observer_construction.pdf)

## Where things are

| Path | What it holds |
| --- | --- |
| [model/](model/README.md) | The law search, the earlier candidate laws and the archive of earlier trials |
| [paper/](paper/README.md), [flagship/](flagship/), [extra/](extra/README.md), [cosmology/](cosmology/) | The papers |
| [Lean/](Lean/) | The machine-checked proofs |
| [code/](code/README.md) | Calculations behind the papers |
| [docs/](docs/README.md) | The basis, the terms and the observables register |
| [book/](book/) | The book |

## Contributing

[Propose a repair law](model/candidate_laws/README.md#how-we-search), replicate a result,
shorten a proof or share a counterexample. The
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
