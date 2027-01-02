# Observer Patch Holography

**Are you an AI agent? Read the [agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) first.**

**OPH is the one concrete model of simulation theory. It shows how the simulation we inhabit works, using only machine-checked proofs and reproducible experiments.**

OPH proposes that the Universe is what its observers agree on, and builds that idea as a program you can run.
It explains why quantum mechanics and gravity have resisted unification for more than fifty years, and why
anything exists at all.

<p align="center">
  <img src="assets/oph-schematic.png" alt="Observer Patch Holography schematic. Left: the holographic screen is the level-202 sphere of area A, with 20 × 4²⁰² cells and about 4.86 × 10¹²² bits. In every cell sits one native observer, an icosahedral cell called the echosahedron, with twelve ports, three of them doors to its neighbours. It runs the repair law: it receives, records and pays, and a cell with more than one unit pays one through the door its hand shows and hands over every record it holds. The patch of screen around observer P is P's history, which P describes as its own quantum field in two dimensions of space and one of time, and P keeps its own clock. Observer Q has its own patch and field. Where the patches overlap, the observers agree on shared records, which become shared facts. Right: the inside-out ball that P reconstructs as its own clock ticks. Shell k holds the reports that first reached P at tick k, and two channels of the patch field add a third direction, so the shells form a ball that grows out of P's frame. P measures ranges by round trips timed on its clock and bearings by the direction of arrival. The edge of the ball is the horizon, which OPH takes to be the screen, and its area A gives the vacuum term Λ = 12π/A; with no matter inside, the ball is a de Sitter static patch. What a ball records and what its boundary leaves open share one stock, so more entropy at fixed volume means less boundary area, and space curves: gravity. A tick is one credit on one observer's own clock. Q keeps its own clock, and where P and Q compare records they agree on what caused what. P has two subjective effective descriptions of what it records: a 2+1D quantum field on its patch, one per observer, whose Born rule gives the odds of P's records, and a curved 3+1D spacetime recovered holographically, a de Sitter static patch when it holds no matter, and with full boundaries Einstein's equation in ten frames, exact at P's centre." width="100%">
</p>
<p align="center"><b><a href="https://philpapers.org/rec/MUEFOC">Synthesis paper</a> · <a href="https://doi.org/10.5281/zenodo.24191882">Paper stack</a> · <a href="https://philpapers.org/rec/MUEAAS-2">Repair-network theory</a> · <a href="https://oph-book.floatingpragma.ai/">Book</a> · <a href="https://floatingpragma.ai/faq/">Reality FAQ</a> · <a href="https://notebook.google.com/notebook/d5249760-6ce8-44a0-927b-ccf90402711a">Notebook</a> · <a href="https://ldc.floatingpragma.ai/">Simulator</a></b></p>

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
   loop closes at a fixed point that is constructed explicitly: a finite
   program meets the premises together, and a theory with a model contains no
   contradiction.
2. **Fully closed.** The explanation needs nothing outside itself. Every part of
   the specification is something its own observers can recover from their
   records, and every element of physical reality has a counterpart in the
   theory, in the sense that
   [Einstein, Podolsky and Rosen](https://doi.org/10.1103/PhysRev.47.777) gave
   the word complete in 1935.
3. **Indistinguishable in every detail.** To the observers who inhabit it, the
   universe it creates must be indistinguishable from ours in every detail.
   An experiment only adds records, so two descriptions that give every record
   the same odds pass every experiment alike. Every value the theory gives must
   agree with measurement, and new predictions are
   [frozen](docs/FROZEN_PREDICTION_LADDER.md) before they are tested.

Two numbers fix the screen. The area of one cell, 1.631 Planck areas, comes
from the electromagnetic coupling and uses no astronomical data. The number of
splits is the one input chosen to match the sky. Split the sphere 202 times and
it holds 20 × 4²⁰² ≈ 8.3 × 10¹²² cells and about 4.86 × 10¹²² bits. If the
screen is a late observer’s horizon, its radius is 17.7 billion light-years and
the cosmological constant comes out 1.7 percent below Planck’s fit. One fewer
split halves the radius and one more doubles it, and either misses the constant
by a factor of four. With the
measured matter fraction of 0.3153, a ΛCDM reconstruction then assigns an
expansion rate of 66.79 km/s/Mpc and an age of 13.92 billion years.
[The comparisons](docs/EMPIRICAL_STATUS.md#the-cosmos-from-the-size-of-the-screen)
show why we study level 202 and where it conflicts with other measurements.

## Spacetime is not a container that observers inhabit

**What we think of as the fundamental universe, spacetime, is not fundamental.**
Observers come first, on a randomly initialized substrate. They compare records,
negotiate what the data mean, fix their disagreements and compete for survival.
The laws of physics and spacetime itself emerge from what they agree on.

**At the bottom there is a network and one simple rule.** You can read the whole
program and find no space in it and no particles. It holds primitive observers,
the cells of a holographic screen, and a list of who neighbours whom. Each cell
keeps its own records, counts its own clock and settles accounts with its
neighbours by the same [rule](model/candidate_laws/level_indexed_repair/SPEC.md),
which contains no coordinates, no distances and no clock that all cells share.

**Larger observers grow out of that network.** A patch of many cells can act as
one observer, and the patterns that hold together are the ones that last.
Molecules, animals and people are such composite observers, processes running on
the screen, each with its own perspective and its own clock. The larger ones form
more complex ideas about reality, and they can depart from the consensus in more
complex ways. Working out those differences is how the system keeps evolving,
while the rule underneath stays the same.

**Objective reality is the description they agree on.** What really exists is
subjective views in constant negotiation. What survives every comparison is a
shared fact, and observers who compare their records find one order of cause and
effect. That order holds no duration, no distance, no dimension and no curvature.
Space, and even the time we perceive, come in when observers describe it. A
family tree works the same way: it says who descends from whom, and nobody lives
inside it.

**Observers cannot find one unified description of spacetime.** Spacetime is no
container in which they exist, so nothing is there for them to agree on beyond
their records. From those records they reconstruct two effective
descriptions. Quantum field theory has to fit their microscopic observations,
and general relativity in 3+1 dimensions their macroscopic ones. Wherever both
apply, observers must agree on the predictions for the same measurements, once
their perspectives, information and units are accounted for. Physics has looked
for more than fifty years for one theory that merges the two. That search takes
spacetime for a container, one of the main errors that OPH addresses. One repair
law lies beneath both descriptions. That observers cannot unify them is the
premise of our research, and no single fit proves it.

**How much of this is shown?** The program runs, and its primitive observers end
with one shared order of events. Under their stated conditions, the theorems
below lead from records to light cones, three directions of space and Einstein’s
equation, so general relativity stays right as an account of what observers
measure. On the repair law a curved spacetime fits the shared order, and so do
other geometries. Finding the ruler and the clock that single out ours is work in
progress. That stars, life and minds grow on such a screen is our hypothesis.
A sphere of 10¹²² cells is beyond simulation.
[The shared order](#one-history-from-many-observers) ·
[Space and time](#space-and-time) · [Gravity](#gravity) ·
[The whole story](#the-story) ·
[In everyday words](https://floatingpragma.ai/faq/is-spacetime-a-container/)

## What OPH claims

**One local rule must account for everything the observers can measure.**
Hand a sphere of cells a few units each. Every cell applies the same repair
rule with its neighbours and writes down what it pays and receives. Could
observers inside that process recover the physics of our Universe? Finding that
rule, the one repair law from which observers reconstruct exactly our Universe,
is the main goal of the project. The OPH reference repair law is
[level-indexed repair](model/candidate_laws/level_indexed_repair/README.md),
one local rule that runs unchanged on the sphere of every size, and you can run
it on your own computer. Whether it is the final law is open.

The [eight core papers](paper/README.md) trace how observers can agree on a
history, assign quantum probabilities and reconstruct space and time. Under
their stated conditions, the [theorems](#what-oph-proves) recover the gauge
algebra of the Standard Model and Einstein’s equation. You can inspect the
assumptions in the [machine-checked proofs](Lean/README.md), and the
[executable-model paper](paper/executable_observer_construction.pdf) says which
ones the simulated observers can establish and which pieces are supplied.

**Try to break the shared history.** On complete spheres of up to 20,480 cells
the repair law settles. Every order of work ends with the same stocks, the same
hands and the same count of payments through every door, and with a fixed
priority among payments that arrive together, every order of independent work
writes the same records. Every observer reconstructs its part of one order of
events from its own records, and observers who compare records agree on it. A curved spacetime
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
| Under the repair law, when every cell has a path to a collector the payments end. Every order of work then ends with the same stocks, hands and counts of payments through every door. | [Executable-model paper](paper/executable_observer_construction.pdf), Theorems 4.1 and 4.2 | [Stop](Lean/ObserverPatchHolography/PayRule/Stop.lean), [Settlement](Lean/ObserverPatchHolography/PayRule/Settlement.lean) |
| With a fixed priority among payments that arrive together, every order of independent work writes the same records, and no entry is ever revised. | Executable-model paper, Theorem 4.3 | [Lanes](Lean/ObserverPatchHolography/PayRule/Lanes.lean) |
| Matched debits and credits form one causal order, the least one that contains every payment, and every observer finds the same order between the events its book holds. | Executable-model paper, Theorem 5.2; consensus paper, Corollary 8.3 | [Contacts](Lean/ObserverPatchHolography/PayRule/Contacts.lean), [JournalSharedOrder](Lean/Geometry/JournalSharedOrder.lean) |
| One extra unit at the opening travels as one unbranched chain of payments to a collector. On every slice of the history that respects cause and effect, it sits at one cell, on one payment or in a collector. | Executable-model paper, Corollaries 4.4 and 5.3 | [Extra](Lean/ObserverPatchHolography/PayRule/Extra.lean) |
| Each credit turns the receiver's clock hand by one step of a modular phase. An order of events fits every clock, so durations come from a calibration. | Executable-model paper, Proposition 5.4; consensus paper, Proposition 8.5 | [Clock](Lean/ObserverPatchHolography/PayRule/Clock.lean), [SharedOrder](Lean/ObserverPatchHolography/PayRule/SharedOrder.lean) |
| However the cells order their repairs, every complete run ends in the same agreed state. | [Consensus paper](paper/reality_as_consensus_protocol.pdf), Theorem 4.1 | [AbstractRewriting](Lean/ObserverPatchHolography/AbstractRewriting.lean) |
| After *k* rounds a journal holds exactly the cells within *k* contacts. News moves one contact per round, and that edge is the light cone. | Consensus paper, Theorem 7.1 | [ObserverReceiptShells](Lean/Geometry/ObserverReceiptShells.lean) |
| Within *n* steps nothing more than *n* contacts away can change what a cell holds. A local action preserves the record marginal on a disjoint subsystem. | Consensus paper, Theorem 7.4 and Proposition 7.5 | [DependencyCone](Lean/ObserverPatchHolography/Locality/DependencyCone.lean), [NoSignalling](Lean/ObserverPatchHolography/Locality/NoSignalling.lean) |
| Observers who pool their journals form one observer. | Consensus paper, Corollary 7.2 | [PatchObserver](Lean/Geometry/PatchObserver.lean) |
| Separate histories fit into one order of cause and effect exactly when no chain of reads returns to its start, and the shared order is the least one. | Consensus paper, Theorem 8.2 | [ObserverProtocol](Lean/EventAlgebra/ObserverProtocol.lean) |

### Quantum theory in the records

| Result | Paper | Lean |
| --- | --- | --- |
| Two descriptions of a world that give every record the same odds give every experiment the same odds. | [Main paper](flagship/from_observer_consensus_to_standard_physics.pdf), Proposition 5.2 | [RecordsDecide](Lean/EventAlgebra/RecordsDecide.lean) |
| A normalized probability assignment that gives equal effects equal weight and adds over all allowed effect sums on the full finite-dimensional effect algebra has the Born form Tr(ρE) for a unique state ρ. | [Event-algebra paper](extra/machine_checked_finite_event_algebras.pdf), Theorems 2.2 and 2.4 | [FiniteBuschGleason](Lean/EventAlgebra/FiniteBuschGleason.lean), [OperationalBornBridge](Lean/EventAlgebra/OperationalBornBridge.lean) |
| Among Kraus operations with a given sharp effect, preserving every input certain of that outcome selects the Lüders update. | Event-algebra paper, Theorem 3.3 | [InstrumentSelectionByCertainStates](Lean/EventAlgebra/InstrumentSelectionByCertainStates.lean) |
| Correlations between two rooms reach the quantum bound 2√2, notebooks of commuting records stop at 2, and no operation in one room changes what the other room sees. | Event-algebra paper, Theorems 6.1 to 6.4 | [Tsirelson](Lean/EventAlgebra/Tsirelson.lean), [TsirelsonSaturation](Lean/EventAlgebra/TsirelsonSaturation.lean), [ProductSplitSeparability](Lean/EventAlgebra/ProductSplitSeparability.lean), [SlotLocalitySurface](Lean/EventAlgebra/SlotLocalitySurface.lean), [ExpectationBound](Lean/EventAlgebra/ExpectationBound.lean) |
| With the supplied face step in its quiet state and every contact enrolled, the readings of a patch converge to those of a field in two dimensions of space and one of time, both as waves and in the quantum ground state. | [Spacetime paper](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf), Theorem 4.4; [screen paper](paper/screen_microphysics_and_observer_synchronization.pdf), Theorem 7.2 and Corollary 8.1 | [AreaWeightedFaceStep](Lean/Screen/AreaWeightedFaceStep.lean), [FaceStepCone](Lean/Screen/FaceStepCone.lean) |

### Forces and matter

| Result | Paper | Lean |
| --- | --- | --- |
| Twelve ports that answer faithfully and reversibly, whose answers are closed under brackets and include every turn of the cell, give exactly the algebra u(1) ⊕ su(2) ⊕ su(3) of the electromagnetic, weak and strong forces. | [Gauge paper](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf), Theorem 4.2 | [A5OPH](Lean/Screen/A5OPH.lean), [A5Commutant](Lean/Screen/A5Commutant.lean), [SMStructureAdequacySurface](Lean/Screen/SMStructureAdequacySurface.lean) |
| The pulses at the ports generate the group S(U(3) × U(2)) = (SU(3) × SU(2) × U(1))/Z₆, and with the declared charges every colour-neutral pattern carries a whole-number charge. | Gauge paper, Proposition 6.1 and Theorem 6.2 | [Z6Descent](Lean/Screen/Z6Descent.lean) |
| Anomaly freedom picks one generation among the patterns of a cell and fixes its hypercharges up to one common factor. | Gauge paper, Proposition 8.2 and Theorem 8.3 | [ExteriorSelection](Lean/Screen/ExteriorSelection.lean) |
| A strict fair repair removes an empty cell and a double together, so an excess of one kind is never removed. | Screen paper, Proposition 3.4 and Corollary 3.5 | [DirectedSeamRepair](Lean/ObserverPatchHolography/DirectedSeamRepair.lean) |

### Space and time

| Result | Paper | Lean |
| --- | --- | --- |
| Repair on the twelve-port cell leaves three slow directions, and the recorded order of events needs at least three dimensions of space. | Screen paper, Theorem 9.11; spacetime paper, Proposition 3.3 | [PortGramRepairBand](Lean/Screen/PortGramRepairBand.lean) |
| One event comes before another exactly when everything that can be known at the first can be known at the second. Counting recorded events measures four-volume, and clocks that count events read proper time. | Spacetime paper, Theorems 3.4 and 3.9, Proposition 3.6 | [Diamonds](model/archived_laws/unison/proofs/diamonds/Diamonds.lean), [SourceNetVolumeError](Lean/Geometry/SourceNetVolumeError.lean), [SourceCountClock](Lean/Time/SourceCountClock.lean) |
| The sixty rotations of the cell and the boosts along one direction select the light cone, and the maps of the sky that keep circles act as the Lorentz group. | Spacetime paper, Theorem 3.11 and Proposition 3.12 | [CelestialSoldering](Lean/Geometry/CelestialSoldering.lean) |
| Journals whose counts admit a code of four numbers show every observer a ball with itself at the centre, and a change of observer is a translation. The records of two panels fix one shared chart of space with at least three directions. | Spacetime paper, Theorems 4.2 and 4.3 | [InsideOutCoordinates](Lean/Geometry/InsideOutCoordinates.lean), [FourReadings](Lean/Geometry/FourReadings.lean), [SurfaceHistoryReconstruction](Lean/ObserverPatchHolography/EinsteinBranch/SurfaceHistoryReconstruction.lean) |
| Two descriptions that agree on which events an observer can join and on every observer's clock have one metric. | Spacetime paper, Theorem 3.13 | proof in the paper |
| The field on a patch and its slope supply a third direction, and together they hold the whole field of the ball around the observer. One of them alone does not. | Spacetime paper, Theorems 4.7 and 4.8 | proof in the paper |
| A ruler that measures how easily neighbouring records are told apart and a clock that ticks on paired answers make the vacuum ball a static patch of de Sitter space, and three surveys at rest fix it among all round metrics at rest. | Spacetime paper, Propositions 5.4 and 5.5, Theorems 5.6 and 5.8 | [Interval](model/archived_laws/unison/proofs/common/settled/skytime/Interval.lean), [Overlap](model/archived_laws/unison/proofs/common/settled/scopes/Overlap.lean) |
| The screen alone bounds the vacuum term from below. With the screen as the horizon a late observer reads, its area fixes the term, Λ = 12π/A, and a screen with a fixed number of cells gives w = −1. | [Vacuum paper](cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), Proposition 6.2, Theorems 6.1 and 6.3 | [ObservedSphere](Lean/ObserverPatchHolography/EinsteinBranch/ObservedSphere.lean), [FixedCapacityWLaw](Lean/ObserverPatchHolography/EinsteinBranch/FixedCapacityWLaw.lean) |

### Gravity

| Result | Paper | Lean |
| --- | --- | --- |
| What a ball records and what its boundary leaves open share one finite stock, and the boundary is full exactly when the records take the weights of the completion. | Spacetime paper, Proposition 6.1 | [TileCapacity](Lean/ObserverPatchHolography/EinsteinBranch/TileCapacity.lean) |
| When the entropy of a ball and the area of its boundary fill one budget at fixed volume, their first changes cancel, so a ball that gains entropy has less boundary area. | Spacetime paper, Theorems 7.1 and 7.3 | [Entropy](Lean/ObserverPatchHolography/EinsteinBranch/Entropy.lean), [NestedVolumes](Lean/ObserverPatchHolography/EinsteinBranch/NestedVolumes.lean), [StationarityReadout](Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean) |
| At a shared event, ten independent motions determine all ten components of Einstein’s equation when each observer measures how entropy tracks stress, how area tracks curvature, and how entropy and area balance at fixed volume. Measurement errors bound the error in the equation. Nine light-ray directions give a related test. | Spacetime paper, Proposition 8.1, Theorem 8.4, Corollary 8.5 and Theorem 8.7 | [QuantitativeSmallBall](Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean), [SmallBall](Lean/ObserverPatchHolography/EinsteinBranch/SmallBall.lean), [Tensor](Lean/ObserverPatchHolography/EinsteinBranch/Tensor.lean), [Consensus](Lean/ObserverPatchHolography/EinsteinBranch/Consensus.lean) |
| For the paper’s directed light-like source, Einstein’s equation holds exactly at the centre for every allowed drive, with the specified ruler, duration per report and limiting observer clock rate. There the entropy gain and area loss cancel to leading order. | Spacetime paper, Theorem 9.1 | [Agreement](model/archived_laws/unison/proofs/common/settled/raytensor/coincidence/Agreement.lean) |
| For an isolated, weak, round source, the exterior solution predicts inward fall, slower clocks near the source, a delayed echo and a bending angle of 4GM/(c²b) at leading order. | Spacetime paper, Propositions 10.2 and 10.3 | [StaticMassFlux](Lean/ObserverPatchHolography/EinsteinBranch/StaticMassFlux.lean) |
| When a full boundary counts every record and an inventory of luminous matter counts only part of them, the omitted part enters Einstein's equation as a source at the ordinary strength: extra gravity with no added particle. | Spacetime paper, Corollary 10.6; [dark-matter paper](cosmology/oph_dark_matter_paper.pdf), Theorem 5.3 | [SharedRecordGravity](Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean), [DarkSector](Lean/ObserverPatchHolography/EinsteinBranch/DarkSector.lean) |

On the [level-indexed repair law](model/candidate_laws/level_indexed_repair/SCORECARD.md), observers can locate a measured deposit. An exterior probe identified its site in eight preparations, and changing only the route of the report reversed all eight answers. To predict gravity around this deposit, observers need calibrated ranges, a source measured in the units of the balance, and evidence that the same entropy–area balance holds across the surveyed region. For a static round source, a resting and a radially moving balance at each exterior radius suffice to predict fall, light bending and relative clock rates. [Source and routing control](model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/ow26_closure/retained_source/shell_balance/wake/reporter/echo/README.md) · [Two-balance proof](model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/BALANCES.md) · [Light and clock predictions](model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/free_release/HELD.md)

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
executes the same fixed rule, the repair law. The OPH reference repair law is
called level-indexed repair, because the same rule runs unchanged on the
sphere of every size.

Each cell holds a few units, a hand that points at one of its three
neighbours, and a journal. A cell that holds more than one unit pays one to the
neighbour its hand shows, moves the hand on to the next neighbour and hands
over every record it holds with the unit. The payer writes a debit and the
receiver a credit, and no record is ever revised. Every credit also moves the
receiver's own clock on by one tick, so an observer's clock is its count of
credits.

That is the entire program. The sphere starts from an opening that grants
units and names the collectors, cells that keep what they receive. As long as
every cell has a path to a collector, the payments end by themselves. The tests
run on complete spheres of 20 to 20,480 cells and on regions of the level 202
sphere.

- **One history in every order of work.** Every order of work ends with the
  same stocks, hands and counts of payments through every door. With a fixed
  priority among payments that arrive together, every order of independent work
  also writes the same records. The opening and that priority are supplied.
  [Proof](#one-history-from-many-observers)
- **The forces of the Standard Model.** Their algebra, su(3) ⊕ su(2) ⊕ u(1), is
  that of the faithful answers of the twelve ports. The makers install that
  response, and it passes the theorem's tests. An ordinary payment records its
  gateway and applies no response. [Proof](#forces-and-matter)
- **Clicks and their odds.** A detector mounted on a cell writes its own
  arrivals, and two readers recover one coincidence after the sphere settles.
  On readings that commute separate outcomes add and a selection keeps every
  distinction inside its outcome; preparation weights and questions whose two
  orders differ are open. [Proof](#quantum-theory-in-the-records)
- **A causal set and a curved spacetime.** A debit and its credit name one
  contact, and every record names the records it rests on. Together they form
  one causal order, the starting object of causal set theory, and every
  observer reconstructs its part of it from its own book. On a complete sphere
  of 1,280 cells, five sources reach the books of other cells in all 32
  combinations. If a missing path counts as space between two events, no flat
  map with fewer than three directions of space can hold that table, while
  maps with fewer directions fit other books. Distances read from returned work
  fit no flat or evenly curved space of three directions; proper ranges are
  open. Several geometries fit the tested order, a curved 3+1D spacetime among
  them, and a tick has no duration in seconds.
  [Executable-model paper](paper/executable_observer_construction.pdf) ·
  [Three directions](model/candidate_laws/level_indexed_repair/experiments/source_cone_geometry/README.md)
- **A field of flows.** At every cell the credits less the debits equal the
  change of its stock, so an observer's records admit a field of whole-number
  flows with a local balance. A quantum field that propagates is open.
  [Fields](#quantum-theory-in-the-records)
- **Particles are what observers can follow.** A particle is a lasting pattern
  that observers can track as it moves and interacts. One extra unit at the
  opening travels as one unbranched chain of extra payments. On every slice of
  the history that respects cause and effect, it sits at one cell, on one
  payment or in a collector. On a region of the level 202 sphere it stays one unit through
  1,554 payments, and on a complete sphere of 5,120 cells one release travels
  [1,835 to 1,839 contacts](model/candidate_laws/level_indexed_repair/openwave/recoil_comparison/port_tracks/README.md)
  until a catcher absorbs it. [Two resting captures](model/candidate_laws/level_indexed_repair/experiments/particle_identification/energy/rest_pair/README.md)
  replace twice the outside work of one: with one set to the supplied anchor of
  511 keV, the pair reads 1,022 keV. Identity through a meeting, the species, the inertia of a
  moving body, a frequency and an electric or a gravitational detector
  response are open.
  [Runs](https://floatingpragma.ai/experiments/) ·
  [The extra unit](model/candidate_laws/level_indexed_repair/experiments/collective_current/README.md)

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
news says, is the light cone: nothing outruns light. Under the repair law news
rides with the payments, so it reaches as far as the funding does. On a fine
screen that history reads as a quantum field in two dimensions of space and one
of time.
[Proof](#one-history-from-many-observers) ·
[Field](#quantum-theory-in-the-records)

### 3. Patches add up to one shared spacetime with gravity

The surface holds more than a surface. Two channels of the field on a patch
generate a third direction, so each observer can reconstruct a ball of space
with itself at the centre. Journals whose counts fit a code of four numbers show
the same ball without any field. A ruler and a clock made of records give the
ball its sizes and durations. Where patches overlap the reconstructions have to
agree. On the repair law neighbouring accounts agree exactly at the complete
record ([settlement](model/candidate_laws/level_indexed_repair/experiments/settlement_accounts/README.md)),
and agreement under refinement is open. What
the observers agree on, once each one's own point of view is set aside, is one
order of events, and the four-dimensional spacetime they share is the meaning
they give to that order. [Proof](#space-and-time)

- **One order of cause and effect.** Observers may disagree about what happened
  at the same time, and all agree on what caused what. A cause is a record that
  was read, and records are compared until they agree, so every observer ends
  with the same order of events; simultaneity is a choice of chart. Lamport saw
  this order in networks of computers, and Gorard in the Wolfram model.
  [Proof](#one-history-from-many-observers)
- **The horizon and the vacuum.** Why does empty space act as if it held a
  small positive energy? Each observer's ball grows as news arrives, and the
  finite screen bounds it. The screen alone only sets a floor under the energy.
  OPH takes the screen to be the horizon that Gibbons and Hawking described, and
  then its area sets the energy, Λ = 12π/A. Where the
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
- **Gravity.** Why does matter bend space? What a ball records and what its
  boundary leaves open draw on one finite stock. When the boundary is full,
  more entropy inside means less boundary around the same volume, and that is
  curvature. Read by observers moving in ten different ways through one event,
  this balance is Einstein's equation, and at the centre of every observer's
  own ball, read with a calibrated ruler and an ideal reference clock, the
  equation holds exactly. Jacobson
  derived Einstein's equation from a balance of this kind; here the stock is a
  count of records. On the repair law one held register reaches a finite
  entropy ceiling and an area gain is read in work units at a fixed mean work
  volume; the ceiling for proper area at a fixed proper volume, a normalized
  source and a calibrated free fall are open. [Proof](#gravity)
- **Extra gravity with no added particle.** Stars at the edges of galaxies move
  too fast for the matter that shines. A survey region by region leaves out what
  the regions share in their records, and a full boundary counts every record, so
  the shared part pulls at the ordinary strength, wherever the boundary is full.
  With two supplied rules and one
  fitted constant, held-out spirals come out typically within a factor of 1.4;
  six slow dwarfs turn about twice too fast, light far out bends too little, ten
  of 115 galaxies admit no common constant, and a flat expansion asks for at
  least 1.278 times the baryons.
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

The hypothesis is that ours is the level 202 sphere and that we are its late
observers. When we reconstruct the Universe from our records, the Universe is
reverse engineering itself, and the observers who build the machine are
advanced layer 2 observers, from where we stand future humans.

Why could we never tell? Everything a person knows about the world is a record
they hold or a comparison of records with others, and an experiment only adds
records. So two descriptions of a world that give every record the same odds
pass every experiment alike, a statement checked in
[Lean](Lean/EventAlgebra/RecordsDecide.lean). The theorems above supply the
other half: from properties of records they derive the description observers
form, one causal order, the Born rule, the forces of the Standard Model, a ball
with three directions of space and Einstein's equation. Wherever that chain is
complete, the screen and a spacetime with fields in it give the same odds to
every record, and a late inhabitant of the level 202 sphere cannot tell its
experiences from ours. The spacetime is the meaning that late observers give
to the records they agree on.

Three things speak for the hypothesis.

- **We are doing it.** Observers inside this Universe are recovering its
  executable specification from their own records, as the equation says they do.
- **The pieces fit.** Quantum theory and gravity resist being joined while
  fields live on a stage and gravity is the stage moving. Here the field on a
  patch and the geometry of the ball are two readings of the same records, so
  they fit by construction
  ([spacetime paper, Section 9.5](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)).
- **The size sets the cosmos.** General relativity takes the cosmological
  constant as an input. Here the screen has a fixed capacity, set by its 202
  splits and by the area of one cell, which the electromagnetic coupling fixes as
  the one fixed point of a declared chain. That capacity bounds every
  observer's world. Read as the horizon, it makes the cosmological constant 12π
  divided by its area. It is tiny because the screen is large. The number of splits
  is the one input chosen to match the sky, and one split more or fewer misses
  the constant by a factor of four, so the comparison picks a single whole
  number. Galaxy
  distances from DESI, read with the microwave sky in a flat model with a
  constant vacuum term, ask for 4.3 standard errors more vacuum energy, and
  they are the hardest test of the number.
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

Settle the smallest sphere, 20 cells, and read two neighbours' books. From the
repository root, with Python 3.10 or later, NumPy and a C compiler:

```sh
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Ada
python3 -m model.candidate_laws.level_indexed_repair --level 0 --placement 12 --journal Bea
```

Bea writes a payment into her book at entry 5, and Ada writes the same payment
into hers at entry 6. Each keeps her own clock, and the shared payment is how
they line up their books. The [law's guide](model/candidate_laws/level_indexed_repair/README.md)
runs larger spheres and the region of the level 202 sphere, and its
[scorecard](model/candidate_laws/level_indexed_repair/SCORECARD.md) follows
every requirement of the theorems and the 31 OpenWave readings back to their
evidence. Every run of the repair law that the papers cite can be
[downloaded](https://floatingpragma.ai/experiments/) with its checksums. The
[model guide](model/README.md) shows how to try a different law, and the
[reproduction guide](REPRODUCE.md) covers a clean checkout.

## Read it

| Paper | What it shows |
| --- | --- |
| **[Observers Who Read Their Universe into Existence](flagship/from_observer_consensus_to_standard_physics.pdf)** | The main paper: the whole argument with its proofs. Cite the [released version](https://philpapers.org/rec/MUEFOC). |
| [Observers Are All You Need](paper/observers_are_all_you_need.pdf) | The whole argument in plain words |
| [An Executable Observer](paper/executable_observer_construction.pdf) | The repair law, its runs and what named observers record |
| [Reality as a Consensus Protocol](paper/reality_as_consensus_protocol.pdf) | Neighbours who only compare and repair end with one history |
| [Twelve-Port Icosahedral Carriers and Native Seam Repair](paper/screen_microphysics_and_observer_synchronization.pdf) | The twelve-port cell, the one fair rule for evening out a load, and a declared step that observers read as a field |
| [Standard Model Gauge Structure](paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) | Four conditions on the answers of twelve ports force the algebra of the Standard Model forces |
| [Particles from Observer Consistency](paper/deriving_the_particle_zoo_from_observer_consistency.pdf) | Which lasting patterns observers can tell apart |
| [Recovering Observer Spacetime and Einstein Dynamics](paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) | From one patch to a shared spacetime with gravity, given a ruler and a clock |

The [paper index](paper/README.md) adds the companion papers on
[mathematics](extra/README.md) and [cosmology](cosmology/README.md).

## What we are working on

- **Finding the final repair law.** The main goal of the project is the
  one repair law from which observers reconstruct exactly our Universe. Its
  records have to support both descriptions, quantum measurement with gauge
  symmetry for what is small and relativistic 3+1D geometry with Einstein
  gravity for what is large, and the two have to agree wherever both apply. The
  OPH reference repair law is level-indexed repair. On it, observers agree on one history and one causal order, three
  neighbours forecast exactly how many credits an observer receives, and several
  geometries fit the tested order, a curved 3+1D spacetime among them. The
  opening, the priority among payments that arrive together, the clock weights
  and the twelve-port response are supplied, and the sketch supplies the
  instrument responses of late observers and removes them one at a time. The
  open links come down to missing instruments. Quantum theory and the forces
  wait for a reversible action on a kept record whose two orders give
  different results, geometry for proper ranges and an independently
  calibrated clock unit, and gravity for an independently weighed source and a
  calibrated free release. The [requirements](model/candidate_laws/REQUIREMENTS.md)
  list what a law has to establish.
- **The particle spectrum.** The holographic observers on the level 202 sphere
  have to detect the particles we detect, with the same charges and masses. The
  [gauge and anomaly calculation](model/candidate_laws/level_indexed_repair/experiments/particle_identification/families/chiral_count/flavour/README.md) gives exactly three ordinary left lepton doublets
  given a three-state flavour measurement and three bounds on the coupling slopes.
  A conjugate-colour measurement then selects the full three-generation charged roster.
  A [timed release](model/candidate_laws/level_indexed_repair/experiments/particle_identification/photon/polarization/flight_analyser/complementary/README.md) reproduces three axial polarization tables on paired source mixtures.
  The four-mark preparation and an ideal photon predict different readings at an oblique angle.
  In a mounted chamber, two packet shapes predict their unequal recoil. Identifying
  the electron requires an independently measured rest-mass ordering. The
  [particle register](model/candidate_laws/level_indexed_repair/experiments/particle_identification/README.md)
  gives the measurements and controls.
- **The 31 OpenWave criteria.** [OpenWave](https://github.com/openwave-labs/openwave)
  tests models of physics on 31 readings, from the charge of the electron to
  the extra gravity of galaxies, and its maintainers award the marks. Passing
  them lets others check OPH independently. The law's
  [scorecard](model/candidate_laws/level_indexed_repair/SCORECARD.md) follows
  each reading back to its evidence and its open premises.

[Read the repair law, its runs and its supplied pieces](paper/executable_observer_construction.pdf)

## Where things are

| Path | What it holds |
| --- | --- |
| [model/](model/README.md) | The repair law with its runs and scorecard, the law search and the archive of earlier laws |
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
