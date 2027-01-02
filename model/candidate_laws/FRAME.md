# The frame a repair law has to fit

**IT'S NEVER ABOUT THE STATE, IT'S ALWAYS ABOUT WHAT OBSERVERS MEASURE, COMPARE AND RECORD AS SHARED AGREED-ON CONSENSUS FACTS.**

**OPH research premise**

**Unification is impossible for the observers.** In OPH there is no pre-existing spacetime container for observers to describe. Observers reconstruct two effective descriptions from their shared records. Quantum field theory must fit their microscopic observations. General relativity in 3+1 dimensions must fit their macroscopic observations. Wherever both descriptions apply, observers must agree on the predictions for the same measurements after accounting for their perspectives, information and units.

**Test the premise that the theorem actually uses.** An observer comparison closes that premise when it establishes it on the same law, calibration and domain. A complete finite chain establishes the predicted comparison even below direct detector resolution. [Premise closure](../../AGENTS.md#closing-a-physical-premise)

**THE SIMULATION STATE IS NOT THE UNIVERSE. A UNIVERSE IS HOW AN OBSERVER SUBJECTIVELY AND EFFECTIVELY DESCRIBES HIS RECORDS ON THE SETTLED SPHERE.**

This holds for the continuum field description and for the spacetime description alike.

A repair law has to fit the whole of OPH at once, and the papers with their proof library are too long to hold in mind during a search. This page is the short form. Keep it in context while you design, run or grade a law. Read the [synthesis paper](../../flagship/from_observer_consensus_to_standard_physics.tex) once in full before your first law. The [basis](../../docs/BASIS.md), the [requirements](REQUIREMENTS.md) and the [word list](../../docs/INTERPRETATION_AND_TERMS.md#the-words) hold the detail.

[Candidate search](README.md) · [Requirements](REQUIREMENTS.md) · [Default scorecard](SCORECARD.md)

## Two sides

**Think of the simulator as a classical computer.** Everything on its side is supplied: the hardware, the software and the law. That covers the screen, the cells with their ports, the opening, the seed, the rule with its memory and constants, and the readers. Name each piece. None of them has to be derived. A reading that a supplied piece fixes is a conditional result, and its report names the piece. ([Declared design choices](../../AGENTS.md#construction-before-uniqueness) · [Keep the outcome fixed](REQUIREMENTS.md#one-list-for-every-candidate))

**The theory is about the other side.** Each cell is an observer that compares with a neighbour and writes down what it learned. Space, time, fields, particles and gravity are effective descriptions of those notebooks. They are found in the records or they are absent. ([The model in one page](../../paper/tex_fragments/THE_MODEL.tex#L7-L10))

## What a law does

1. **It simply repairs disagreements between neighbouring cells.**
2. **Its cells are classical.** Quantum behaviour belongs to the observers' description of their records. Where a law describes the inside of a cell by a Hilbert space, as the reference law does, that description is part of the supplied rule.
3. **One account gives one history.** The account is the size of the sphere, the rule and one seed, from which the opening and every coin are drawn. The run is a deterministic computation from that seed. For an observer inside it the coins are chance. ([Synthesis paper, the account](../../flagship/from_observer_consensus_to_standard_physics.tex#L299-L309))
4. **It stops by itself.** A settled sphere allows no further repair, and every order of work ends in the same settled sphere with the same records. ([Synthesis paper, one outcome and one history](../../flagship/from_observer_consensus_to_standard_physics.tex#L483-L520))
5. **It never revises a record.** A repair writes a fresh record and changes none written before. Loads and other working values change while the repair runs. ([Screen paper, records only accumulate](../../paper/screen_microphysics_and_observer_synchronization.tex#L1869-L1883))

## The observer interface

An observer is whatever implements this interface. Every cell does. The interface comes with the observer and is supplied. A law is written against it: the law says what neighbours ask each other across it and what they write down.

| Part | What an observer has | Source |
|---|---|---|
| **Ports** | Twelve ports per cell, three of them gateways to its neighbours. The cell answers the turns of its ports reversibly on a finite-dimensional space. The twelve answers are independent and closed under commutators, and each proper turn of the cell is carried out by the cell's own response. | [A1 and A2](../../docs/BASIS.md#the-three-premises) |
| **Shared pages** | Each contact is one page that both neighbours read, each from its own side. They agree when the two readings match. A loop of contacts returns what no private renaming can remove. | [Patch net](../../paper/reality_as_consensus_protocol.tex#L175-L185) · [what a renaming can hide](../../paper/reality_as_consensus_protocol.tex#L587-L597) |
| **Repair moves** | What two neighbours may do when their readings of a shared page differ. The law chooses among them. | [A1](../../docs/BASIS.md#the-three-premises) · [four properties of a repair](../../paper/reality_as_consensus_protocol.tex#L222-L237) |
| **Memory** | A journal of ordered, versioned records that only grows. After k versions it holds the first readings of exactly the cells within k contacts, copied unchanged. The patch around an observer and the history of what it has heard are the same records. | [The model in one page](../../paper/tex_fragments/THE_MODEL.tex#L42-L48) · [synthesis paper](../../flagship/from_observer_consensus_to_standard_physics.tex#L512-L523) |
| **Record algebra** | Written records commute. Each is read again with certainty, and all of them can be read together. | [Consensus paper](../../paper/reality_as_consensus_protocol.tex#L114-L116) · [event algebras](../../extra/machine_checked_finite_event_algebras.tex#L188-L195) |
| **Clock** | The count of its own records. OPH reads the clock as the calibrated modular flow of the observer's own state. In the reference construction each cell carries a hand that turns by one fixed amount per version. That turn is the modular flow of a declared reference state, so n versions advance the modular parameter by n equal steps. The flow moves the hand and leaves every written record in place. A duration in seconds needs a calibration. | [The model in one page](../../paper/tex_fragments/THE_MODEL.tex#L58-L66) · [the hand and its modular phase](../../paper/executable_observer_construction.tex#L579-L621) · [clocks and shared events](../../paper/screen_microphysics_and_observer_synchronization.tex#L1762-L1799) · [the clock as a modular flow](../../extra/machine_checked_finite_event_algebras.tex#L1203-L1210) |
| **State** | Its table of expectations about records that others can check. | [Synthesis paper](../../flagship/from_observer_consensus_to_standard_physics.tex#L2380-L2385) |
| **Checkpoint** | Its records, the state it can access, its interface with its neighbours and the instruments that act on it. Worker numbers, queue positions, timestamps and retries belong to the computation. | [Screen paper, what an observer must keep](../../paper/screen_microphysics_and_observer_synchronization.tex#L1808-L1824) |

**Observers agree wherever their journals overlap.** The history that a set of observers shares is an order: (i, m) comes before (j, n) exactly when m + d(i, j) ≤ n. The order holds no duration. ([Synthesis paper](../../flagship/from_observer_consensus_to_standard_physics.tex#L1175-L1195))

**A patch of cells is an observer too.** A cell is a native observer. Composite observers like us are patches of very many cells. A patch keeps its pooled journal by the rule of a single journal and reads the ball around itself. ([The model in one page](../../paper/tex_fragments/THE_MODEL.tex#L49-L52) · [a patch of observers is an observer](../../flagship/from_observer_consensus_to_standard_physics.tex#L892-L909))

**No global clock exists.** A pass, a sweep, a scheduler step and a round are no elapsed time. Time in a field description is an observer's clock. Fields are effective descriptions of the records of observers on the settled sphere, and the order in which the repair ran leaves no trace in any journal. ([Consensus paper](../../paper/reality_as_consensus_protocol.tex#L919-L924))

**Keep two clocks apart.** The clock of a cell is its count of records with the turn of its hand. It comes with the observer, and in the reference law no load, field or loop reading depends on the hand. The clock of a ball is the modular flow of the quiet state of the field on that ball, and the gravity chain reads the first law on it. That second flow is a property of the settled records. A patch whose state is flat on the answers it allows has the identity as its flow, and nothing in its description moves. ([The hand acts on nothing else](../../paper/executable_observer_construction.tex#L597-L621) · [the clock of a ball](../../flagship/from_observer_consensus_to_standard_physics.tex#L1940) · [a flat patch](../archived_laws/double_check/README.md#why-nothing-interferes))

## What each theorem takes from a law

| Link | The law supplies | Observers then have | Source |
|---|---|---|---|
| Consensus | A whole number that every repair lowers, and local forks that rejoin. Two neighbours who copy each other have no unique outcome: use a fixed priority, or records that are only added. | One settled sphere and one set of records for every order of work | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L485-L520) · [consensus](../../paper/reality_as_consensus_protocol.tex#L313-L324) |
| Fair repair | Locality, conservation, fairness and a record of each repair | The equal split, a fair coin for an odd unit, a table of chances | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L390-L429) |
| Loops | Carry rules on the contacts | Loop products that no repair removes | [Consensus](../../paper/reality_as_consensus_protocol.tex#L509-L557) |
| Gauge algebra | Twelve ports that answer faithfully and reversibly on a finite-dimensional Hilbert space, with the proper turns | su(3) ⊕ su(2) ⊕ u(1) | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L668) · [A1, A2](../../docs/BASIS.md#the-three-premises) |
| Probabilities | Experiments whose effects do not all commute, equal weights for equal effects, and answers that fit read in one experiment | The trace rule with exactly one state. The update needs an operation that leaves certain states alone. | [Event algebras](../../extra/machine_checked_finite_event_algebras.tex#L338-L374) |
| Shared records | Records that can all be read together | A table of chances, rereading with certainty, and a bound of 2 on the score of two separated readers | [Event algebras](../../extra/machine_checked_finite_event_algebras.tex#L360-L374) · [synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L1079-L1094) |
| Field on a patch | The wave step on all contacts, the quiet state and the action unit, all supplied. The step is a declared time step. | A free massless quantum field in two dimensions of space and one of time. A classical field fits the readings of the reference law as well. | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L1003-L1037) |
| Depth | Two compatible channels of one free field in the quiet state | A free field in three dimensions of space and one of time, and the observer's ball. Two such channels have not been found on the reference law. | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L1415-L1552) |
| Gravity | A full boundary, with each joint record of ball and exterior counted once. Entropy plus area at its ceiling at fixed volume. The first law on the modular clock of the ball. | Stationarity and the Einstein relation in ten frames | [Synthesis](../../flagship/from_observer_consensus_to_standard_physics.tex#L1673-L1750) |
| Particles | Localized excitations that persist, move and interact in observers' records on their clocks | Matter that sources that gravity | [Requirements, OPH-18](REQUIREMENTS.md#one-list-for-every-candidate) |

The event-algebra theorems take the state, the question and the split between two readers as inputs ([closing remark](../../extra/machine_checked_finite_event_algebras.tex#L1346-L1347)). The first three rows and the counting half of the gravity row are statements about records and hold for classical values.

## Mistakes that cost a search

1. **Judging a law by what happens while the repair runs**: a wave that travels from sweep to sweep, a defect that hops once per sweep. Judge the settled records and what an observer reads on its own clock.
2. **Reading a count of steps as time.**
3. **Asking whether a law has a clock.** Every observer has one. Ask what the clock times: which records change with it, and whether the flow of a patch moves anything.
4. **Writing a law past the interface.** A carrier of its own with part of the ports, or with no journal and no hand, leaves the first premise open. State which parts of the interface the law implements.
5. **Asking that a supplied piece be derived.**
6. **A law that runs forever or draws an earlier record again**, such as a bath or a constant retry rate.
7. **A theorem for the wrong kind of repair.** The entropy inequality and the proved case of A3 belong to the conditional redraw. The repair that settles is a different map, and no theorem links the settled spheres of a law to that redraw. ([Lean](../../Lean/Thermodynamics/FiniteConditionalRepair.lean#L42-L45))
8. **Expecting the event-algebra theorems to produce questions that exclude each other.** They take them as inputs.
9. **Reporting a state, a wiring or a spectrum of the simulator as a result.** It is a diagnostic of the computation.

## Checks before any larger run

1. The complete port response (A1), on the observer interface.
2. Agreement on shared readings (A2).
3. The entropy optimum under the agreed constraints (A3).
4. **What the clock times.** Which records change along an observer's own count? Take the state of a patch as its table of expectations about the settled records. Does its modular flow move any reading? A state that is flat on the answers it allows generates the identity. ([Double Check](../archived_laws/double_check/README.md#why-nothing-interferes))
