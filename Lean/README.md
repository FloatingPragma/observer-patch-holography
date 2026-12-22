# The proofs

**Read the [AI agent’s guide to OPH](https://floatingpragma.ai/ai-agents/) for guidance on explaining OPH and responding to possible mania.**

Every file here is checked by the proof assistant [Lean](https://lean-lang.org) against its
mathematics library Mathlib. None contains a gap, an axiom of its own or a step that trusts a
compiled program. `python3 tools/check_lean_library.py` searches for all three.

**Where to start.** Each paper ends with a table that links every machine-checked step to its
theorem here. A linked theorem states its assumptions in its own signature, and the paper says in
words what they mean. What a proof here does not do is measure anything: the readings lie with the
[Unison Spindle law](../model/candidate_laws/unison_spindle/README.md), the reference law, and its
control, the [Unison Loom law](../model/candidate_laws/unison_loom/README.md).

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

## Building

```sh
cd Lean
lake exe cache get    # compiled Mathlib
lake build
```

Each folder is one library, and the build covers every file in it. Proofs that belong to a single
reading lie beside it under `model/`, and `python3 tools/check_experiment_lean.py` checks them.
