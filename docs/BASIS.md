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
observers make of their records.

This page states the theory: its five parts with what supports each of them,
the rules it keeps, its three premises, its numbers and what would refute it.
[Interpretation and terms](INTERPRETATION_AND_TERMS.md) explains the words.

## The five parts

**1. Layer 1 computes the laws.** The surface is a sphere of triangles. Every
triangle holds one native observer: an icosahedral cell with twelve ports, the
echosahedron. Native observers are not conscious and do not think. Each one
executes a single fixed rule. The main goal of the project is the unifying
repair law, the one with which observers reconstruct exactly our Universe. Its
reference candidate is the [repair law](../model/candidate_laws/janus/README.md)
called Janus, after the two faces of its comparison: one looks back at the last
answer, the other forward to the next request. Each cell keeps one of the
twelve directions of its icosahedron. A neighbour asks it for a direction q.
The cell draws one private reference direction u among the twelve, with weight
proportional to |q·u|, and reports two signs, that of its current direction p
against u and that of q against u. The neighbour returns their product:
agreement confirms q, disagreement reverses it, and the cell keeps the result
as its new direction. Both keep the whole page, and the cell also sends its
earlier pages, so the questioner holds the cell's journal up to that reply.
Each cell answers each of its three neighbours once, in a fixed order, seals
the three replies with the three receipts, and passes on every seal it holds
until every cell holds every seal. The law is tested on screens of 20 and 80
cells, and the makers supply the weighting of the private draw. Its records
give one shared history, the odds of a qubit measurement for the tested
questions, and one causal order. Clocks, distances, a particle that moves and
gravity are open research on the same law. The sphere starts from a random
opening, which is to say from nothing, and the cells repair until every
question is answered and every record delivered. What their repairs leave
standing are the laws of physics.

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
cells received on screens of 20 and 80 cells that the repair law's own repair
settled. *Calculated* means computed from the law itself. A recorded entry names
its row and status on the [scorecard](../model/candidate_laws/janus/SCORECARD.md)
where one applies.

| Part | Proved | Recorded on the repair law | Open link |
| --- | --- | --- | --- |
| 1 · Layer 1 | Repairs that end and join locally give one shared history whatever their order, for every finite network ([Lean](../Lean/ObserverPatchHolography/AbstractRewriting.lean)). Four plain requirements leave one fair repair rule ([paper](../paper/screen_microphysics_and_observer_synchronization.pdf)). Twelve faithful, closed port answers that turn with the cell form the algebra su(3) ⊕ su(2) ⊕ u(1) and no other ([paper](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf)). Records are local and probabilities add over disjoint events ([event algebras](../extra/machine_checked_finite_event_algebras.pdf)). | Every order of ready work gives the same replies, receipts, seals and collections, and no earlier record is revised (OPH-01 Partial). Under the supplied draw the two signs of a page have the probabilities of a qubit measurement and a fair bit, and successive questions reproduce rank-one conditioning (OPH-02 Partial, OPH-03 Conditional). The installed twelve-port response meets the hypotheses of the gauge theorem for that apparatus (OPH-06 Closed). | Before the seal a neighbour's second entry can come before an entry it depends on: the early-version memory condition. A common experiment for two scaled measurements that a qubit allows together. A matter current, the global form of the group, and which lasting excitation is which known particle |
| 2 · Patch is history | The journal after *k* rounds is the contact ball of radius *k* ([Lean](../Lean/Geometry/ObserverReceiptShells.lean)). With a declared wave step that counts as a time step, observers describe the readings of a patch as a free quantum field in 2+1 dimensions ([paper](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)). | Version 4 + r of a cell holds every seal within r contacts. Observers predict every next total of arriving decisions from their neighbours' counts: 200 on two runs of 20 cells, and 2,640 on three runs of 80 cells once origin addresses are kept. On refined screens, under fresh independent requests, the totals approach a Gaussian field on the surface whose covariance is the area two hexagonal balls share, and that field obeys a local equation along six directions (OPH-11 Open). | A quantum field that propagates on the law's records. The arrival field describes the spread of received information: a changed probe at one cell reverses its own replies and leaves the other cells' own replies unchanged |
| 3 · Shared spacetime | Two surface channels of the free field rebuild the 3+1 dimensional field in the ball. Who read whose record is one causal order. In the vacuum case, given a ruler and a clock, the ball is a static de Sitter patch. Balances of entropy and area, read on small balls in ten frames, give Einstein's equation, and the balance holds wherever a ball's records fill its boundary ([paper](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf)). | The dependencies of all recorded events form one causal order, the same for every observer where their records overlap. On 80 cells its 1,200 events admit a curved 3+1D realization. That metric is constructed to fit the order, other geometries fit too, and a tick has no duration in seconds (OPH-10 Open). | Calibrated clocks and independent ranges that fix one metric (OPH-09, OPH-10). The two-channel reconstruction on the law's records. A measured source, an area response and the ten frames that turn the budget of entropy and area into the balance (OPH-12 to OPH-17) |
| 4 · Layer 2 | The pooled journal of a patch is the ball around the patch: a patch of observers is an observer ([Lean](../Lean/Geometry/PatchObserver.lean)). | Recorded: pooled observers agree on every seal they share. | A pattern that observers can follow after release (OPH-18). Hypothesis: stars, life and minds form on this sphere. A sphere of that size is beyond simulation. |
| 5 · Self-reference | The premises have a model that runs, so they hold together without contradiction, and one specification gives one history. | Calculated: the size of the level 202 sphere gives values for the cosmological constant, the expansion rate and the age. | Experiment: predictions that differ from the classical theories, fixed before the data are read |

## Where the repair law meets established fields

**Causal sets.** The records of the repair law form a finite partial order of
events: who read whose record. That order is the starting object of causal set
theory ([Bombelli, Lee, Meyer and Sorkin](https://doi.org/10.1103/PhysRevLett.59.521);
[review by Surya](https://arxiv.org/abs/1903.11544)), and an order alone fixes
much of a spacetime's geometry (Malament). OPH takes the causal order as the
observers' shared fact. The order arises from local repair and recorded reads
on a finite screen, every observer reconstructs it from its own book, and no
points are sprinkled at random into a given manifold. On 80 cells its 1,200
events admit a curved 3+1D realization constructed to fit the order, and the
arrival field on the same records has a 2+1D continuum limit with a transport
equation along six directions. Volume from counting, the causal-set link
between number and volume, and a metric fixed by independent ranges and clocks
are open.

**Bit-string physics and discrete process physics.** The law exchanges two
signed bits per question and returns their product as the decision, and its
probabilities come from counting signs over a finite set of directions. This
places it beside the bit-string physics of H. Pierre Noyes and David McGoveran
([Foundations of a discrete physics](https://www.slac.stanford.edu/pubs/slacpubs/4500/slac-pub-4526.pdf)),
with roots in Parker-Rhodes's combinatorial hierarchy, and beside Michael
Manthey's work on distributed computation, in which exclusion and co-occurrence
of processes build Clifford and quaternion structure
([A combinatorial bit bang leading to quaternions](https://arxiv.org/abs/quant-ph/9809033)).
OPH shares their aim of physics from finite, discrete, sequential events and
sign arithmetic. It starts from observers' records and their consensus on a
holographic screen, derives qubit odds for its tested questions under a
supplied draw, and makes no claim about coupling constants from bit counting.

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

No range or clock reading on the repair law selects a geometry: a tick has no
duration in seconds. Its records give the first half in part. Every observer
reconstructs one causal order of events from its own book, and from the seal on
each collection is a ball of contacts. On 80 cells that order admits a curved
3+1D realization constructed to fit it, and other geometries fit too. A ruler
and the clock rate of a resting reflector would tell them apart, and in the
vacuum case the readings then make the static de Sitter patch, which is proved.
For the second half the step from the balance of entropy and area to
Einstein's equation is a theorem, and so is the balance wherever a ball's
records fill its boundary. Turning this into the balance on the law's records
needs a measured source, areas, clocks and ten frames, which are ongoing
research (OPH-12 to OPH-17 Open). Two steps have no proof: that the ruler and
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

On the repair law (A1 Partial) the screen has 20 or 80 cells with twelve
directions each, and the installed port response passes the rank, bracket,
turn and pulse tests. Early neighbour memory and the restoration of a live
checkpoint are the open research steps.

### A2 · Agreement on meaning

*Where observers share data, they agree on what the data mean.*

An interpretation J assigns operational meaning to data and commutes with every
restriction to an overlap, every change of labels, every translation through a
seam and every refinement: J_O(res_{P→O} d_P) = J_O(τ_{Q→P} res_{Q→O} d_Q). Every
proper turn *a* of a carrier is carried out by the carrier's own reversible
response: a unitary U_a, the product of an element of the connected response
group and an element that commutes with it, with U_a D(v) U_a⁻¹ = D(a·v).

A2 alone gives no global state and no unique end of the repairs.

On the repair law (A2 Partial) proper turns and marked half-links preserve the
comparison. The open step compares a parent journal with independently settled
children under a specified restriction.

### A3 · Maximum randomness

*What agreement leaves free is as random as it can be.*

Among all families of patch states that satisfy the recovered constraints, the
realized one minimizes Σ_P w_P D(ρ_P‖τ_P): the relative entropy to a declared,
compatible reference τ, summed over a finite cover of observers that separates
the feasible states, with strictly positive weights.

A3 is relative to its reference. It gives no mixing, no dynamics and no
independence beyond the constraints.

On the repair law (A3 Conditional) complete journals have a unique optimum for
positive weights, including a full view, and a reference that uses the same
pole weights as the draw. Changing those weights changes the optimum, so the
result holds under the supplied draw.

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

**The same repair must explain why an observer can use both quantum mechanics and curved 3+1D spacetime to predict new measurements.** The unitary structure in A1 and A2 constrains the port response. It does not by itself choose the probabilities of records or the update after a measurement. On the repair law the makers supply the weighting of the private draw that gives the probabilities of the tested questions. The [criteria for one law](../model/candidate_laws/README.md#criteria-for-one-law) ask what forces those rules and how the same exchanges produce a measurable gravitational response.

Each theorem chain states its premises. The ones below are put in by hand or wait on a measurement. Every result that
uses one says so where it is stated. The [scorecard of the repair law](../model/candidate_laws/janus/SCORECARD.md)
says which of them its records discharge, with each row's status. The premises its records leave open are ongoing
research on the same law.

**Declared pieces of the construction.** They define the model; no record of the law returns them.

| Premise | What it assumes | Used in |
| --- | --- | --- |
| Twelve ports | Each cell answers through twelve ports; they belong to the architecture of the cell. On the repair law the twelve directions of a cell are the corners of an oriented icosahedron, and an installed two-column actuator carries one signed direction per pulse. That response meets the hypotheses of the gauge theorem (OPH-06 Closed); the reported signs alone admit other generators. | [Gauge](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) |
| Draw and instrument | The weight proportional to \|q·u\| of the private reference direction, the opening direction and the three fixed request and pole pairs of each cell, the fixed order in which a cell answers its neighbours, the shared chart of directions and the clock hand with its modular phases are supplied. The clock hand changes no reply. Readers add charts, clock conversions and areas, each named where it is used. | [Model](../paper/executable_observer_construction.pdf) |
| Unit of time | None is declared. A version counts one commitment of a cell, the work steps of a simulator carry no clock meaning, and elapsed time needs a calibration (OPH-09 Open). | [Model](../paper/executable_observer_construction.pdf) |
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
| Additive weights | Observers' frequencies of answers add over effects. On the repair law the full page has the probabilities of a qubit measurement under the supplied draw (OPH-02 Partial). Two scaled measurements that a qubit allows together have no common experiment, so additivity on the full effect domain is the open step. | [Event algebras](../extra/machine_checked_finite_event_algebras.pdf) |
| Stationarity at fixed volume | For balls at their record bound, record entropy plus area over 4G_N is stationary at fixed volume. Open on the repair law: an entropy and area ceiling at fixed volume for physical cuts (OPH-15). | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Conserved stress | The stress in the ten frames is the conserved energy and momentum of the source whose records the counter reads. Open on the repair law: a conserved measured stress and its regional first law (OPH-14). | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Ten frames | One area survey and one independent clock read the same events as the source counter, in ten moving frames on the same small balls. | [Spacetime](../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.pdf) |
| Global form of the gauge group | Carrying the code round closed routes at many sizes selects one of the four groups with the algebra su(3) ⊕ su(2) ⊕ u(1). Open on the repair law (OPH-08). | [Gauge](../paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.pdf) |
| Spin and chirality | Matter of the law carries spin 1/2 and a chirality that observers read in the reconstructed 3+1 field. Open on the repair law: an excitation that moves after release, and its identification with a known particle (OPH-18). | [Particles](../paper/deriving_the_particle_zoo_from_observer_consistency.pdf) |
| Fixed screen count | The number of screen states stays fixed while distances grow, and the vacuum density is inversely proportional to it. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), [de Sitter](../extra/de_sitter_time_advance_sign_from_fixed_screen_capacity.pdf) |
| Screen as horizon | The whole screen is the horizon that a late observer reads, its area 12π/Λ as that observer measures it with its own ruler and clock. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf) |
| Flat history with matter | The late observer's readings are reconstructed as a flat expansion of pressureless matter and vacuum, the ΛCDM fit. That reconstruction turns the vacuum term into the present expansion rate and an age. | [Vacuum](../cosmology/oph_cosmological_vacuum_and_structure_formation.pdf), [data contracts](../cosmology/oph_cosmology_data_likelihood_contracts.pdf) |
| Loss rate of the sky spectrum | The large-scale sky spectrum loses the fraction P/48 of its power per factor e in scale. With it n_s = 0.96602. | [Early sky](../cosmology/oph_inflation_without_inflaton_observer_screen_synchronization.pdf) |
| The whole record gravitates | The ten-frame bounds hold for the whole record of a ball, shared records included. | [Dark sector](../cosmology/oph_dark_matter_paper.pdf) |
| Galactic composition rules | The extra mass of a source scales with radius and its square adds over sources. The two rules leave one constant a₀, fitted to galaxies. | [Dark sector](../cosmology/oph_dark_matter_paper.pdf) |
| Lossless horizon | A horizon evolves without loss and holds e^(A/4) states. The ledger theorems hold for every finite system; their reading on a black hole needs this premise. | [Black-hole ledger](../cosmology/oph_black_hole_information_ledger.pdf) |
| Spacetime and electrons for photons | Photon records travel on a supplied expanding spacetime and meet supplied electrons. | [Photon transport](../cosmology/oph_boltzmann_transport_derivation.pdf) |
| Transfer to continuum Yang–Mills | The transfer test holds, so the gap of the finite repair process is the gap of the continuum Hamiltonian. | [Yang–Mills](../extra/yang_mills_gap_clay_problem.pdf) |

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
