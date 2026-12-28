# The proofs

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

Every file here is checked by the proof assistant [Lean](https://lean-lang.org) against its
mathematics library Mathlib. None contains a gap, an axiom of its own or a step that trusts a
compiled program. `python3 tools/check_lean_library.py` searches for all three.

**Where to start.** Each paper ends with a table that links every machine-checked step to its
theorem here. A linked theorem states its assumptions in its own signature, and the paper says in
words what they mean. What a proof here does not do is measure anything: the readings lie with the
[repair law](../model/candidate_laws/level_indexed_repair/README.md), level-indexed repair, and the
[executable-model paper](../paper/executable_observer_construction.pdf) says which theorem premises its records
discharge.

| Folder | What it proves |
| --- | --- |
| [`ObserverPatchHolography/`](ObserverPatchHolography/) | Repairs that end in one state whatever their order, and the [chain from entropy to Einstein's equation](ObserverPatchHolography/EinsteinBranch/) on small balls |
| [`Geometry/`](Geometry/) | A journal after k rounds is the ball of k contacts, a patch of observers is an observer, and orders of events that look like spacetime |
| [`ObservableNormalForms/`](ObservableNormalForms/) | When visible data settle the end of every repair |
| [`EventAlgebra/`](EventAlgebra/) | The quantum rules on finite systems: weights, updates, rereading and Bell tests |
| [`Screen/`](Screen/) | The symmetry of a cell with twelve ports, the groups it admits, and the wave on the repaired surface |
| [`Computation/`](Computation/) | A fixed network of cells that computes, with its running time |

The other folders hold what these build on.

## What a law has to establish

Start with [A1–A3](../docs/BASIS.md#the-three-premises). [CoreAxioms](ObserverPatchHolography/CoreAxioms.lean) checks the boundary template and gives structures for parts of these premises. The written basis also specifies the complete port response and the action of proper turns. A candidate must supply the actual realization, including the A3 minimizer for its constraints.

Use the [single checklist](../model/candidate_laws/REQUIREMENTS.md) to trace each result to the first open hypothesis on that law. The [Born bridge](EventAlgebra/OperationalBornBridge.lean#L214) uses normalized record weights and a common refinement of compatible effects. The [sharp update theorem](EventAlgebra/InstrumentSelectionByCertainStates.lean#L430) also needs the operation to preserve every input certain of that outcome. Establish both on the delivered records. The [Lorentz determinant](Geometry/CanonicalLorentzModule.lean#L100) gives an algebraic form whose physical interpretation needs calibrated clocks and ranges. [Local algebras](QFT/LocallyCovariantLimit.lean#L1226) give commutation under the causal net and refinement hypotheses. Matching the field and its dynamics to observer readings is a further step. The [small-ball premises](ObserverPatchHolography/EinsteinBranch/SmallBall.lean#L102) include stationarity, the matter kernel and the area identity. When the law’s repair and records establish every input on the same domain, credit the implied reading.

**What the repair law discharges.** Each theorem stays as proved; the law's part is discharged, supplied or open, as the [executable-model paper](../paper/executable_observer_construction.pdf) records row by row. The folder [PayRule](ObserverPatchHolography/PayRule/) proves the properties of the rule itself.

* [CoreAxioms](ObserverPatchHolography/CoreAxioms.lean): the installed port response has rank twelve, closed brackets and all sixty turns (A1), every debit matches its credit and every turn relabels the installed generators (A2), and the joint relative entropy is least at the supplied uniform law of nine starting pairs (A3). Open research: agreement on all overlaps and under refinement, and a reference that selects the actual histories.
* [Newman's lemma](ObserverPatchHolography/AbstractRewriting.lean#L97) and [PayRule](ObserverPatchHolography/PayRule/): the payments end for every opening with a finite stock and a path to a collector, every order of work with the same grants gives the same stocks, hands and gateway counts, the lane rule writes one history, and no record is revised (OPH-01). The priority among payments that arrive together is supplied and changes which record comes first.
* The Born bridge: on a definite opening every ordinary reading is certain or impossible, and odds enter through a supplied ensemble (OPH-02). Open research: odds that no supplied piece fixes, and questions that do not commute.
* The sharp update: two readers capture two clicks of a mounted program (OPH-03). Open research: a sharp instrument of the rule.
* The [gauge type](Screen/SMStructureAdequacySurface.lean#L195): the installed twelve-port response meets its hypotheses, which gives u(1) ⊕ su(2) ⊕ su(3) for that apparatus (OPH-06). An ordinary payment applies no response. Open research: the response on a content that observers follow (OPH-07) and the global form of the group (OPH-08).
* The [shared order](EventAlgebra/ObserverProtocol.lean#L127) and the Lorentz determinant: matched debits and credits generate one causal order, every observer has a clock in its credits, and charts with one, two and three directions fit the tested books (OPH-09, OPH-10). Open research: a sideways range with an independently calibrated clock that fixes one metric.
* The local algebras: the books admit a field of whole-number flows with a local balance (OPH-11). Open research: a quantum field on the same records.
* The small-ball premises: open on this law (OPH-12 to OPH-17), and Lean checks the implication from the entropy ceiling at fixed volume to the forecast of a second ruler. Open research: the ceiling premise on the law's records, a measured source and its area response, and the identity of a travelling excitation (OPH-18).

## Building

```sh
cd Lean
lake exe cache get    # compiled Mathlib
lake build
```

Each folder is one library, and the build covers every file in it. Proofs that belong to a single
reading lie beside it under `model/`, and `python3 tools/check_experiment_lean.py` checks them.
