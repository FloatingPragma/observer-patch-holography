# Repair laws

**OPH research premise**

**Unification is impossible for the observers.** In OPH there is no pre-existing spacetime container for observers to describe. Observers reconstruct two effective descriptions from their shared records. Quantum field theory must fit their microscopic observations. General relativity in 3+1 dimensions must fit their macroscopic observations. Wherever both descriptions apply, observers must agree on the predictions for the same measurements after accounting for their perspectives, information and units.

**One law must explain quantum measurement, force the gauge symmetry, and let observers recover quantum fields and curved 3+1D spacetime governed by Einstein gravity.** Start from what the same observers measure, compare and record on their own clocks after repair and delivery on a settled sphere.

**Keep the whole theory in context.** A law has to fit all of OPH at once: what an observer is, what its records and its clock are, and what each theorem takes from a law. The papers and the proof library are too long to hold in mind during a search, and a search that loses them judges the state of the computation in place of the observers' records. [The frame a repair law has to fit](FRAME.md) is the short form. Keep it open while you design, run or grade a law.

[One requirements list, starting with A1–A3](REQUIREMENTS.md) · [Default scorecard](SCORECARD.md) · [How to start a scorecard](../evaluation/README.md#one-scorecard-for-every-law)

**Study the foundations before proposing a law.** Start with the [three premises](../../docs/BASIS.md#the-three-premises) and [what OPH proves](REQUIREMENTS.md#what-oph-already-proves) about Lorentz symmetry, gauge forcing, holographic stationarity and quantum measurement. Explain what one primitive operation supplies for the complete port response, agreement on shared readings and constrained maximum randomness. Test the earliest doubtful implication before scaling up.

## Current laws

### Reference · level-indexed repair

The [level-indexed repair directory](level_indexed_repair/) contains the [runnable law and replay instructions](level_indexed_repair/README.md), [specification](level_indexed_repair/SPEC.md), [rule](level_indexed_repair/RULE.md), [experiments](level_indexed_repair/README.md#reproduce-the-measurements), [observer trials](level_indexed_repair/observer_trials/README.md), [OpenWave comparisons](level_indexed_repair/openwave/README.md) and [scorecard](level_indexed_repair/SCORECARD.md). From the repository root, `python3 -m model.candidate_laws.level_indexed_repair --level 0` settles the smallest sphere.

We seek one repair law whose records support both effective descriptions. Level-indexed repair v0.1 is the OPH reference repair law: one local rule at every size. A home with more than one unit pays one unit through the door its hand points at, moves the hand to the next of its three doors and hands over every record it holds. The payer writes a debit, the receiver writes a credit and advances its own clock, and no record is ever revised. With finite funding and a path from every home to a collector the payments end, and the final stocks, hands and payment counts through every door are the same for every order of work. An observer's clock is its own count of credits. The [executable-model paper](../../paper/executable_observer_construction.pdf) states the rule, its proofs, its supplied pieces and the standing of every requirement row, and its settled spheres are [public with their data](https://floatingpragma.ai/experiments/). The scorecard grades every OpenWave row locally. Stability (OW-04) is solved for one extra unit released on a measured background, which stays one localized unit until a collector takes it.

<a id="experiment-on-level-indexed-payments"></a>

The [reference-law experiment list](level_indexed_repair/README.md#reproduce-the-measurements) includes studies using additional comparison memory. The [experiment list of the Large Defect Collider](https://ldc.floatingpragma.ai/experiments.html) opens each experiment in its player, which shows only what the named observer holds at each entry.

## Archive

The [archive](../archived_laws/README.md) preserves the earlier laws with their scorecards and reproducible comparisons. It includes [Janus](../archived_laws/janus/README.md), the reference candidate before level-indexed repair, and the [experiments built on Janus](../archived_laws/README.md#janus-and-its-experiments).

## Criteria for one law

A law that assumes the Born rule or prescribes the quantum update after a measurement can test their consequences. It remains incomplete until it explains why those rules follow from repair. A programmed gauge action, a supplied metric and an imposed Einstein equation leave the corresponding derivations open. No current law closes all four chains on one construction.

Use the [same scorecard](SCORECARD.md) for every candidate. Once the joint OPH assessment closes, check all 31 [OpenWave criteria](REQUIREMENTS.md#how-openwave-is-assessed) on that law. Existing benchmark results retain their original scope.

## How we search

**Work backwards from a prediction before proposing a rule.** For example, what change in the return time of a signal would a particular observer infer from a source measured independently? Find the [paper argument and Lean inputs](REQUIREMENTS.md#one-list-for-every-candidate) for that prediction. Follow each input back to the first missing comparison.

Look for the simplest repair that supplies several of those comparisons together. Could the same exchange identify a quantum outcome, carry the measured current, mark a clock event and locate the source on a regional boundary? Derive what that exchange must preserve, what may change and what A3 leaves random. A proposed connection needs a proof that the readings refer to the same events and scales.

Use [the gravity example](REQUIREMENTS.md#gravity) to see how a finite implication can save an experiment. Test only the open premise, with a control that could distinguish a rival explanation. A complete chain earns its observable consequence on the proved domain, even below direct detector resolution.
