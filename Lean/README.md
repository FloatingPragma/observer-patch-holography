# The proofs

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

Every file here is checked by the proof assistant [Lean](https://lean-lang.org) against its
mathematics library Mathlib. None contains a gap, an axiom of its own or a step that trusts a
compiled program. `python3 tools/check_lean_library.py` searches for all three.

**Where to start.** Each paper ends with a table that links every machine-checked step to its
theorem here. A linked theorem states its assumptions in its own signature, and the paper says in
words what they mean. What a proof here does not do is measure anything: the readings lie with the
[repair law](../model/candidate_laws/janus/README.md), and its
[scorecard](../model/candidate_laws/janus/SCORECARD.md) says which theorem premises its records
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

**What the repair law discharges.** Each theorem stays as proved; the law's part is discharged, conditional or open, as its [scorecard](../model/candidate_laws/janus/SCORECARD.md) records on screens of 20 and 80 cells.

* [CoreAxioms](ObserverPatchHolography/CoreAxioms.lean): the installed port response and the proper turns realize parts of A1 and A2 (A1 Partial, A2 Partial), and complete journals meet the A3 minimizer for a reference with the same pole weights as the draw (A3 Conditional). Open research: early neighbour memory, restoring a live checkpoint, and agreement between independently settled parent and child journals.
* [Newman's lemma](ObserverPatchHolography/AbstractRewriting.lean#L97): termination and local joining hold on the law's records, so every order of work gives the same replies, receipts, seals and collections, and earlier records are never revised (OPH-01 Partial). Open research: the early-version memory condition, since before the seal a neighbour's second entry can come before an entry it depends on.
* The Born bridge: under the supplied pole draw the full page has the probabilities of a qubit measurement and a fair bit (OPH-02 Partial). Open research: a common experiment for two scaled measurements that a qubit allows together, which the bridge's common refinement requires.
* The sharp update: successive questions reproduce rank-one conditioning through the signed direction update (OPH-03 Conditional). Open research: a degenerate outcome that keeps a distinction, and conditioning told apart from reset.
* The [gauge type](Screen/SMStructureAdequacySurface.lean#L195): the installed twelve-port response meets its hypotheses, which gives u(1) ⊕ su(2) ⊕ su(3) for that apparatus (OPH-06 Closed). Open research: a matter current (OPH-07) and the global form of the group (OPH-08).
* The [shared order](EventAlgebra/ObserverProtocol.lean#L127) and the Lorentz determinant: the dependencies of all recorded events form one causal order, and on 80 cells its 1,200 events admit a curved 3+1D realization constructed to fit it (OPH-10 Open). Open research: calibrated clocks and independent ranges that fix one metric (OPH-09).
* The local algebras: under fresh independent requests the totals of arriving records have a 2+1D Gaussian continuum limit with a local equation along six directions (OPH-11 Open). Open research: a quantum field that propagates on the same geometry.
* The small-ball premises: open on this law (OPH-12 to OPH-17). Open research: a measured source and its area response, and a moving excitation (OPH-18).

## Building

```sh
cd Lean
lake exe cache get    # compiled Mathlib
lake build
```

Each folder is one library, and the build covers every file in it. Proofs that belong to a single
reading lie beside it under `model/`, and `python3 tools/check_experiment_lean.py` checks them.
