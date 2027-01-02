# The OPH basis

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

Observer Patch Holography proposes that the Universe is what its observers
agree on. There is no hidden stage and no objective state behind the scenes.
Observers keep records, compare them with their neighbours and repair the
differences. What survives every comparison is a shared fact. Space, time,
fields and particles are the language observers use to describe those facts.

The usual picture puts space and time first, as a stage, with one state of the
world whether or not anyone records it. It is the natural view from inside, as a
flat Earth is the natural view from a field, and like the flat map it makes
puzzles: a state of rest that nobody finds, a wave function that must collapse
somewhere, quantum fields that resist joining gravity, a vacuum energy that field
theory puts many orders of magnitude too high. With observers and their records
first, each puzzle has a plain reason, and the reason is a theorem or a run.
General relativity and quantum field theory stay right, as the descriptions
observers make of their records. Observers cannot unify the two, because
spacetime is no container in which they exist. Quantum field theory has to fit
their microscopic observations and general relativity in 3+1 dimensions their
macroscopic ones, and wherever both apply, observers must agree on the
predictions for the same measurements. This is the
[premise of our research](INTERPRETATION_AND_TERMS.md).

This page states the theory: its five parts with what supports each of them,
the rules it keeps, its three premises, its numbers and what would refute it.
[Interpretation and terms](INTERPRETATION_AND_TERMS.md) explains the words.

## The five parts

**1. Layer 1 computes the laws.** The surface is a sphere of triangles. Every
triangle holds one native observer: an icosahedral cell with twelve ports, the
echosahedron. Native observers are not conscious and do not think. Each one
executes a single fixed rule. The main goal of the project is the one
repair law from which observers reconstruct exactly our Universe. The
OPH reference repair law is level-indexed repair, one local rule that runs unchanged
on the sphere of every size
([executable-model paper](../paper/executable_observer_construction.pdf)). A
cell holds a stock of units, a hand that points at one of its three gateways,
and a journal. A cell that holds more than one unit pays one through the
gateway its hand shows, moves the hand to the next gateway and hands over every
record it holds with the unit. The payer writes a debit and the receiver a
credit, both name the same contact, and no record is ever revised. Every credit
turns the receiver's clock hand by a fixed modular phase. The sphere starts
from an opening that grants units and names collectors, cells that keep what
they receive, and with a finite stock and a path from every cell to a collector
the payments end by themselves. The opening, the priority among payments that
arrive together, the clock weights and the twelve-port response are supplied.
The rule is settled on complete spheres of up to 20,480 cells and on regions of
the level 202 sphere, and every run is
[public with its data](https://floatingpragma.ai/experiments/). Its records
give one shared history, one causal order, a clock in every observer's
credits and one released unit that persists until it is absorbed. Click odds
that no supplied piece fixes, a proper distance, the species of a particle and
its identity through a meeting, and a normalized source of gravity are open
research on the same law.
What the repairs leave standing are the laws of physics.

**2. A patch of the surface is a history.** Every observer keeps a journal and
adds what its neighbours knew one round earlier. After *k* rounds the journal
holds exactly the cells within *k* contacts. So the history of an observer is
written on the patch of settled surface around it. On a fine screen that history
reads as a quantum field in two dimensions of space and one of time.

**3. Patches add up to one shared spacetime with gravity.** Two channels of the
field on a patch generate a third direction, so each observer reconstructs a
ball of space around itself. Where patches overlap the reconstructions agree.
Together the observers hold one order of events: one four-dimensional spacetime.
What is inside a ball has to fit on its boundary, and that balance is gravity.

**4. Layer 2 grows in that world.** On stable laws, lasting patterns build up:
stars, solar systems, planets, molecules, plants, animals, humans. These are
composite observers, patches of very many cells that act as one, and their
repairs grow ever more flexible and intelligent. Natural selection works from
the ground up. At the bottom a pattern persists or repair erases it. Higher up
patterns copy themselves, and Darwin's argument takes over. The law underneath
never changes. The patterns do.

**5. The Universe reads itself into existence.** The basic equation of OPH is
self-reference, T(U) = U. A universe that explains itself without breaking the
laws of logic exists. The hypothesis is that ours is the sphere split 202 times,
20 × 4²⁰² ≈ 8.3 × 10¹²² native observers, built by advanced layer 2 observers:
future humans, seen from where we stand. OPH does not prove that we are its
inhabitants. It shows that the holographic world that emerges in that sphere
would be indistinguishable, to its observers, from our Universe.

## What carries each part

*Proved* means a theorem. *Recorded* means computed from the records that named
cells received on spheres that the repair law's own repair settled. *Calculated*
means computed from the law itself. A recorded entry names its requirement row,
OPH-01 to OPH-20, whose standing on the repair law the
[executable-model paper](../paper/executable_observer_construction.pdf) states
with the runs behind it.

| Part | Proved | Recorded on the repair law | Open link |
| --- | --- | --- | --- |
| 1 · Layer 1 | Repairs that end and join locally give one shared history whatever their order, for every finite network ([Lean](../Lean/ObserverPatchHolography/AbstractRewriting.lean)). Four plain requirements leave one fair repair rule ([paper](../paper/screen_microphysics_and_observer_synchronization.pdf)). Twelve faithful, closed port answers that turn with the cell form the algebra su(3) ⊕ su(2) ⊕ u(1) and no other ([paper](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)). Records are local and probabilities add over disjoint events ([event algebras](../extra/machine_checked_finite_event_algebras.pdf)). | The payments end for every opening with a finite stock and a path to a collector. For every order of work with the same grants the final stocks, hands and gateway counts agree, the lane rule writes one history, and no record is revised; a payer's budget and its neighbour's count agree on every contact exactly at the complete record (OPH-01). On a definite opening every ordinary reading is certain or impossible, and odds enter through a supplied ensemble; on commuting readings disjoint outcomes add, and a selection keeps every distinction inside its outcome (OPH-02, OPH-03). The installed twelve-port response meets the hypotheses of the gauge theorem for that apparatus, and an ordinary payment applies no response (OPH-06). | The priority among payments that arrive together changes which record comes first. Preparation weights that no supplied piece fixes, questions whose two orders differ and coherence inside a degenerate outcome (OPH-02, OPH-03). The port response on a content that observers follow, the global form of the group, and which lasting excitation is which known particle (OPH-07, OPH-08, OPH-18) |
| 2 · Patch is history | The journal after *k* rounds is the contact ball of radius *k* ([Lean](../Lean/Geometry/ObserverReceiptShells.lean)). With a declared wave step that counts as a time step, observers describe the readings of a patch as a free quantum field in 2+1 dimensions ([paper](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)). | A record travels one contact per exchange. In the rule alone a record travels only with a unit, so news ends where the funding ends, and the sketch also publishes at every service, so a book grows as a ball around its observer. At every cell the credits less the debits equal the change of stock, so the books admit a field of whole-number flows with a local balance (OPH-11). | A quantum field on the law's records (OPH-11) |
| 3 · Shared spacetime | Two surface channels of the free field rebuild the 3+1 dimensional field in the ball. Who read whose record is one causal order. In the vacuum case, given a ruler and a clock, the ball is a static de Sitter patch. Balances of entropy and area, read on small balls in ten frames, give Einstein's equation, and the balance holds wherever a ball's records fill its boundary ([paper](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)). | A debit and its credit name one contact, and every record names the records it rests on. Together they generate one causal order, and every observer reconstructs its part from its own book. Charts with one and two directions fit some tested books; on one survey ten label-free pairs fit no flat chart with two directions when an absent paid path counts as spacelike, and nine events admit no chart with one. Distances read from returned work fit no flat or evenly curved space of three directions. Three neighbours forecast an observer's receipt count exactly, and a credit has no measured duration (OPH-09, OPH-10). One held register reaches a finite entropy ceiling, and an area gain is read in work units at a fixed mean work volume (OPH-15). | Proper ranges and a proper-time unit that fix one metric (OPH-09, OPH-10). The ceiling for proper area at a fixed proper volume, a normalized source, a calibrated free release and the ten frames that turn the budget of entropy and area into the balance (OPH-12 to OPH-17) |
| 4 · Layer 2 | The pooled journal of a patch is the ball around the patch: a patch of observers is an observer ([Lean](../Lean/Geometry/PatchObserver.lean)). | Recorded: one unit more at the opening travels as one unbranched chain of extra payments until it is absorbed, and two captures at rest replace exactly twice the work of one on a standard anchored at a supplied 511 keV (OPH-18). | Identity through a meeting, the species, the inertia of a moving body, a frequency and the response of an electric or a gravitational detector (OPH-18). Hypothesis: stars, life and minds form on this sphere. A sphere of that size is beyond simulation. |
| 5 · Self-reference | The premises have a model that runs, so they hold together without contradiction, and one specification gives one history. | Calculated: the size of the level 202 sphere gives values for the cosmological constant, the expansion rate and the age. | Experiment: predictions that differ from the classical theories, fixed before the data are read |

## Where the repair law meets established fields

**Causal sets.** The records of the repair law form a finite partial order of
events: a debit and its credit name one contact, and every record names the
records it rests on. That order is the starting object of causal set
theory ([Bombelli, Lee, Meyer and Sorkin](https://doi.org/10.1103/PhysRevLett.59.521);
[review by Surya](https://arxiv.org/abs/1903.11544)), and an order alone fixes
much of a spacetime's geometry (Malament). OPH takes the causal order as the
observers' shared fact. The order arises from local repair and recorded reads
on a finite screen, every observer reconstructs it from its own book, and no
points are sprinkled at random into a given manifold. Charts with one and two
directions fit some tested books, ten label-free pairs of one survey fit no flat
chart with two directions when an absent paid path counts as spacelike, and
nine events admit no chart with one direction. Volume from counting, the causal-set link
between number and volume, and a metric fixed by independent ranges and clocks
are open.

**Abelian networks and the sandpile.** The payment rule is a rotor router, an
abelian network in the sense of Bond and Levine and a relative of the sandpile
of Bak, Tang and Wiesenfeld. Dhar showed for the sandpile that every order of
topplings ends in the same state. On the repair law every order of work with
the same grants ends with the same stocks, hands and gateway counts, which the
Lean library checks. OPH adds the records: what each payment hands over, and
the order of events that observers reconstruct from their books.

**Confluent rewriting.** One shared history from every order of work is
Newman's lemma, the property that also gives causal invariance in the Wolfram
model (Wolfram; Gorard).

## Central hypothesis for space and gravity

The hypothesis is that each observer recovers a growing three-dimensional
view from its own records on the two-dimensional screen. It measures a
distance and two angles. A growing view alone leaves the geometry open.
Clocks, light returns and free motion can test which geometries agree with
the records, a static de Sitter patch among them. A separate prediction is that the boundary area of a
region at fixed volume shrinks as the entropy inside grows.

Two observers on the repair law can predict their receipt counts per grant from
the contacts. Their [count ratio changes when the donor changes](../model/candidate_laws/level_indexed_repair/experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/README.md),
and [three neighbours forecast](../model/candidate_laws/level_indexed_repair/experiments/transverse_survey/reciprocal_beams/boundary_range/free_return/triangle_clock/traffic_control/README.md)
an observer's receipt count exactly. The physical duration of a credit is open. Every observer
reconstructs its part of one causal order of events from its own book, and
charts with one, two and three directions fit different tested books. Distances
read from returned work fit no flat or evenly curved space of three directions. A proper ruler
and the clock rate of a resting reflector would decide, and in the
vacuum case the readings then make the static de Sitter patch, which is proved.
For the second half the step from the balance of entropy and area to
Einstein's equation is a theorem, and so is the balance wherever a ball's
records fill its boundary. On the law's records one held register reaches a
finite entropy ceiling, and an area gain is read in work units at a fixed mean
work volume. The ceiling for proper area at a fixed proper volume, a normalized
source, calibrated clocks and ten frames are open (OPH-12 to OPH-17). Two steps have no proof: that the ruler and
clock are those of independent instruments, and the same balance away from the
centre of a ball in ten frames.

Match shared events before comparing observers. Distinguish growth of the
surveyed region, changing distances between bodies and the inferred horizon
radius.

An observer who emerges late can measure traces of earlier repairs.
For example, it can compare the heights of acoustic peaks in the microwave
sky it records today. An expansion history is one way to explain such
readings. Connecting an epoch in that history to earlier repairs requires
a demonstrated relation between the records and the reconstructed clock.
The repair order alone supplies no cosmic dates.

## Self-reference, spelled out

Call U a complete history, observers and their records included.

- **D(U)** is the account of U's rules and size that observers inside U can
  recover from their own records.
- **R** takes such an account, has the machine built inside U, and runs it. The
  result is a history.

The equation asks that the two steps lead back to the start:

**T(U) = R(D(U)) ≅ U.**

The sign ≅ says that the two histories agree in everything observers can read,
and in how those readings answer to an intervention. The builders and their
machine belong to U, so the run is U itself, seen from the inside. It is no
second world and no tower of copies.

**Why does such a universe exist?** The equation needs no outside, no first
cause and nobody to start it. With nothing outside, nothing could admit one
consistent solution and refuse another. So every consistent solution is a valid
universe, and OPH claims no unique architecture. It shows that this one is a
complete solution, free of contradiction, and proposes that we live in it. The
cell, the law and the size of the sphere need no other justification: they are
what we, the observers, recover, and they work.

**Ours is rigid.** Our Universe is one very specific solution, and nothing in it
can be changed alone. Twelve faithful port answers force exactly the forces of
the Standard Model. Two surface channels give exactly one more direction, so
space has three. Four plain requirements leave one fair repair rule, and dropping any
one of them breaks it. A journal only grows, so time runs forward for every
observer. One split more or fewer changes the cosmological constant fourfold.

**What speaks for it.** Observers inside this Universe are recovering its
executable specification from their own records, as the equation says observers
do. The forces of the Standard Model, quantum records and the geometry behind
gravity fit in the same process. And a value comes out for a number that general
relativity takes as an input.

**What decides.** Experiment. The research asks which fields observers
reconstruct and where their predictions part from general relativity and the
Standard Model. Such predictions are
[frozen on the Bitcoin blockchain](FROZEN_PREDICTION_LADDER.md) before the data
are read.

## Two rules

**Nothing outside.** Nothing may be appealed to that observers inside cannot
recover from their records: no external computer, no background space, no
universal clock. A round of the repair, a row of a data file or a coordinate in a
picture is no physical time or place until an observer's clock and ruler make it
one. Observer 0 is the centre of a level 202 region. Its first record is time
zero for observer 0 and for nobody else.

**Agreement.** Two observers agree when their records coincide on everything
both can read. Let x_P be the record of observer P, and let r restrict a record
to the part O that P shares with Q. Then they agree when

**r_O(x_P) = τ(r_O(x_Q)),**

where τ translates between their two conventions at the seam. A statement is a
shared fact on a set of observers when this holds for every pair of them that can
compare. Loops of such comparisons have to close. What a loop returns when it
does not close is what physics calls a gauge field.

## The three premises

The theorems use three assumptions. Each is stated in words and then exactly.
The machine-readable form is [`CoreAxioms.lean`](../Lean/ObserverPatchHolography/CoreAxioms.lean).

### A1 · The screen and its observers

*The observers sit on a sphere, each with twelve ports, and the sphere of our
Universe is the one split 202 times.*

There is an observer patch net on an oriented spherical screen. Each local
carrier has twelve primitive ports, the vertices of an oriented triangular
boundary with 30 edges and 20 faces. Carriers join through typed seams and
coherent triple overlaps, refine to an oriented spherical support, and expose
local state, readback, records, repair moves and checkpoints. The complete
infinitesimal port response is an injective real-linear map D: ℝ¹² → 𝔲(H) into
the skew-Hermitian operators of a finite-dimensional unitary space H, and its
image is closed under commutators.

A1 alone gives no agreement, no end of the repairs and no named force.

On the repair law the screen has 20·4^L cells with twelve ports each, three of
them gateways, and the installed port response has rank twelve, closed
brackets and all sixty turns. That instrument is supplied, and an ordinary
payment applies no response.

### A2 · Agreement on meaning

*Where observers share data, they agree on what the data mean.*

An interpretation J assigns operational meaning to data and commutes with every
restriction to an overlap, every change of labels, every translation through a
seam and every refinement: J_O(res_{P→O} d_P) = J_O(τ_{Q→P} res_{Q→O} d_Q). Every
proper turn *a* of a carrier is carried out by the carrier's own reversible
response: a unitary U_a, the product of an element of the connected response
group and an element that commutes with it, with U_a D(v) U_a⁻¹ = D(a·v).

A2 alone gives no global state and no unique end of the repairs.

On the repair law every debit matches its credit by contact and payload, and
every turn relabels the installed generators. Two observers holding several
candidate sites agree on one and acknowledge it. Agreement on all overlaps and
under refinement is the open step.

### A3 · Maximum randomness

*What agreement leaves free is as random as it can be.*

Among all families of patch states that satisfy the recovered constraints, the
realized one minimizes Σ_P w_P D(ρ_P‖τ_P): the relative entropy to a declared,
compatible reference τ, summed over a finite cover of observers that separates
the feasible states, with strictly positive weights.

A3 is relative to its reference. It gives no mixing, no dynamics and no
independence beyond the constraints.

On the repair law the joint relative entropy is least at the supplied uniform
law of nine starting pairs. A reference that selects the actual histories is
open.

## The numbers

| Reading | Value | Compared with |
| --- | --- | --- |
| Native observers at level 202 | 20 × 4²⁰² ≈ 8.26 × 10¹²² | Recovered: the band from galaxy distances and stellar ages admits this whole number only |
| Area of one cell | 1.63097 Planck areas | Set by the electromagnetic coupling, a fixed point forced by self-consistency |
| Cosmological constant | 1.0708 × 10⁻⁵² m⁻² | 1.7% below the Planck satellite's value; 4.3 standard deviations below the DESI DR2 and microwave fit |
| Expansion rate, with Planck's matter fraction 0.3153 | 66.79 km/s/Mpc | Planck 67.4 ± 0.5; distance ladder 73.04 ± 1.04, 6.0 standard deviations higher |
| Age and start of acceleration that the ΛCDM reconstruction assigns, same input | 13.92 billion years, redshift 0.63 | Follow from the two rows above |
| Dark energy equation of state | w = −1 | The same as a cosmological constant |

One split more or fewer changes the cosmological constant by a factor of four.
`python3 -m model cosmology` recomputes these values, and
[Empirical status](EMPIRICAL_STATUS.md) lists every comparison with measured data.

## Open premises

**The same repair must explain why an observer can use both quantum mechanics and curved 3+1D spacetime to predict new measurements.** The unitary structure in A1 and A2 constrains the port response. It does not by itself choose the probabilities of records or the update after a measurement. On the repair law every ordinary reading of a definite opening is certain or impossible, and the odds of a click enter through a supplied ensemble. On commuting readings disjoint outcomes add and a sharp selection keeps every distinction inside its outcome; whether it keeps coherence there is open. The [criteria for one law](../model/candidate_laws/README.md#criteria-for-one-law) ask what forces those rules and how the same exchanges produce a measurable gravitational response.

Each theorem chain states its premises. The ones below are put in by hand or wait on a measurement. Every result that
uses one says so where it is stated. The [executable-model paper](../paper/executable_observer_construction.pdf)
says which of them the records of the repair law discharge, row by row. The premises its records leave open are ongoing
research on the same law.

**Declared pieces of the construction.** They define the model; no record of the law returns them.

| Premise | What it assumes | Used in |
| --- | --- | --- |
| Twelve ports | Each cell answers through twelve ports; they belong to the architecture of the cell. On the repair law the twelve ports sit at the corners of an oriented icosahedron, three of them gateways, and the installed response meets the hypotheses of the gauge theorem for that apparatus (OPH-06). An ordinary payment records its gateway and applies no response. | [Gauge](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) |
| Opening and instrument | The opening with its grants, hands and collectors, the priority among payments that arrive together, the reference weights of the clock hand and the twelve-port response are supplied. The clock hand changes no payment. Readers add charts, clock conversions and areas, each named where it is used. | [Model](../paper/executable_observer_construction.pdf) |
| Unit of time | None is declared. A credit turns the clock hand by a fixed modular phase, the work steps of a simulator carry no clock meaning, and elapsed time needs a calibration. Three neighbours forecast a hidden clock's receipts exactly, and a proper-time calibration is open (OPH-09). | [Model](../paper/executable_observer_construction.pdf) |
| Map to the fine-structure constant | The map from the coupling read inside one cell to the measured constant, with its running and matching, is declared. For each declared map the fixed point that self-consistency forces is unique. It sets the area of one cell, P l_P² with P = 1.6309682414, and the same P sets the vacuum and the spectral slope. The coupling is no input from observation. | [Fine structure](../extra/fine_structure_constant_derivation.pdf), [vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf) |

**Inputs from observation.** They are calibrations; agreement with them tests nothing.

| Premise | What it assumes | Used in |
| --- | --- | --- |
| Level 202 | The sphere of 20 × 4²⁰² cells. Distance ratios and stellar ages select it: the band around its expansion rate excludes both neighbouring levels. That our Universe runs on it is the hypothesis. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), [data contracts](../cosmology/oph_cosmology_data_likelihood_contracts.pdf) |
| Matter share | Ω_m = 0.3153 from Planck 2018, with pressureless matter conserved. It enters the present expansion rate and age. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf) |
| Area calibration | A full surface holds area/(4G_N) records, with η = ln 2/(4πL²), so G_N ln 2 = πL². This fixes the coupling and predicts no number. | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Ruler and clock | Observers read distinguishability distance as proper length and the rate of a paired-tally clock as the lapse. Under these readings an empty ball is the static de Sitter patch, the vacuum case. One returned signal and one independent duration on the same events would establish them. | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |

**Physical premises that a measurement on the law can close.**

| Premise | What it assumes | Used in |
| --- | --- | --- |
| Additive weights | Observers' frequencies of answers add over effects. On the repair law every ordinary reading of a definite opening is certain or impossible, and odds enter through a supplied ensemble; disjoint outcomes add exactly (OPH-02). Odds that no supplied piece fixes and questions that do not commute are the open step. | [Event algebras](../extra/machine_checked_finite_event_algebras.pdf) |
| Stationarity at fixed volume | For balls at their record bound, record entropy plus area over 4G_N is stationary at fixed volume. On the repair law one held register reaches a finite entropy ceiling, and an area gain is read in work units at a fixed mean work volume; the ceiling for proper area at a fixed proper volume is open (OPH-15). | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Conserved stress | The stress in the ten frames is the conserved energy and momentum of the source whose records the counter reads. Open on the repair law: a conserved measured stress and its regional first law (OPH-14). | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Ten frames | One area survey and one independent clock read the same events as the source counter, in ten moving frames on the same small balls. | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Global form of the gauge group | Carrying the code round closed routes at many sizes selects one of the four groups with the algebra su(3) ⊕ su(2) ⊕ u(1). Open on the repair law (OPH-08). | [Gauge](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) |
| Spin and chirality | Matter of the law carries spin 1/2 and a chirality that observers read in the reconstructed 3+1 field. On the repair law the extra unit travels as one chain until it is absorbed. Open: identity through a meeting, the inertia of a moving body, a frequency, an electric or a gravitational detector response, and its identification with a known particle (OPH-18). | [Particles](../paper/deriving_the_particle_zoo_from_observer_consistency.pdf) |
| Fixed screen count | The number of screen states stays fixed while distances grow, and the vacuum density is inversely proportional to it. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), [de Sitter](../extra/de_sitter_time_advance_sign_from_fixed_screen_capacity.pdf) |
| Screen as horizon | The whole screen is the horizon that a late observer reads, its area 12π/Λ as that observer measures it with its own ruler and clock. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf) |
| Flat history with matter | The late observer's readings are reconstructed as a flat expansion of pressureless matter and vacuum, the ΛCDM fit. That reconstruction turns the vacuum term into the present expansion rate and an age. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), [data contracts](../cosmology/oph_cosmology_data_likelihood_contracts.pdf) |
| Loss rate of the sky spectrum | The large-scale sky spectrum loses the fraction P/48 of its power per factor e in scale. With it n_s = 0.96602. | [Early sky](../cosmology/oph_inflation_without_inflaton_observer_screen_synchronization.pdf) |
| The whole record gravitates | The ten-frame bounds hold for the whole record of a ball, shared records included. | [Dark sector](../cosmology/oph_dark_matter_paper.pdf) |
| Galactic composition rules | The extra mass of a source scales with radius and its square adds over sources. The two rules leave one constant a₀, fitted to galaxies. | [Dark sector](../cosmology/oph_dark_matter_paper.pdf) |
| Lossless horizon | A horizon evolves without loss and holds e^(A/4) states. The ledger theorems hold for every finite system; their reading on a black hole needs this premise. | [Black-hole ledger](../cosmology/oph_black_hole_information_ledger.pdf) |
| Spacetime and electrons for photons | Photon records travel on a supplied expanding spacetime and meet supplied electrons. | [Photon transport](../cosmology/oph_boltzmann_transport_derivation.pdf) |
| Mixing for continuum Yang–Mills | After one round of blur and repair every reading has changed by a fixed share of its spread, at one rate for all lattice spacings. That carries a gap to every continuum limit of local readings. Open. | [Yang–Mills](../extra/yang_mills_gap_clay_problem.pdf) |

## What would refute this

- **The agreement theorem.** A finite network in which two orders of work leave
  different shared journals, or a journal that is no contact ball.
- **The forces.** Twelve faithful, closed port answers that turn with the cell
  and form another algebra. In nature: a confirmed colour-neutral particle with a
  fractional charge.
- **The size.** A dark energy that changes with time, or an established vacuum
  density Ω_Λh² that excludes 0.305. Either one rules out the level 202 sphere as
  the screen of our Universe. The fit with DESI gives 0.324 ± 0.004, so this test
  is under way.
- **The reconstruction.** Two surface channels, measured on the law's own
  histories, that fail to rebuild the field in the ball.
- **Gravity.** An area survey on the source's own events in which the boundary
  does not shrink at fixed volume while the entropy grows, or an independent
  clock that disagrees with the forecast.
- **A frozen prediction.** Any target of the
  [ladder](FROZEN_PREDICTION_LADDER.md) that fails under the rule fixed with it.
