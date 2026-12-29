# Repair laws

**One law must explain quantum measurement, force the gauge symmetry, and let observers recover quantum fields and curved 3+1D spacetime governed by Einstein gravity.** Start from what the same observers measure, compare and record on their own clocks after repair and delivery on a settled sphere.

**Keep the whole theory in context.** A law has to fit all of OPH at once: what an observer is, what its records and its clock are, and what each theorem takes from a law. The papers and the proof library are too long to hold in mind during a search, and a search that loses them judges the state of the computation in place of the observers' records. [The frame a repair law has to fit](FRAME.md) is the short form. Keep it open while you design, run or grade a law.

[One requirements list, starting with A1–A3](REQUIREMENTS.md) · [Default scorecard](SCORECARD.md) · [How to start a scorecard](../evaluation/README.md#one-scorecard-for-every-law)

**Study the foundations before proposing a law.** Start with the [three premises](../../docs/BASIS.md#the-three-premises) and [what OPH proves](REQUIREMENTS.md#what-oph-already-proves) about Lorentz symmetry, gauge forcing, holographic stationarity and quantum measurement. Explain what one primitive operation supplies for the complete port response, agreement on shared readings and constrained maximum randomness. Test the earliest doubtful implication before scaling up.

## Current laws

### Reference · level-indexed repair

The [level-indexed repair directory](level_indexed_repair/) contains the [runnable law and replay instructions](level_indexed_repair/README.md), [specification](level_indexed_repair/SPEC.md), [rule](level_indexed_repair/RULE.md), [experiments](level_indexed_repair/README.md#reproduce-the-measurements), [observer trials](level_indexed_repair/observer_trials/README.md), [OpenWave comparisons](level_indexed_repair/openwave/README.md) and [scorecard](level_indexed_repair/SCORECARD.md). From the repository root, `python3 -m model.candidate_laws.level_indexed_repair --level 0` settles the smallest sphere.

We are looking for the final repair law: the unifying law with which observers reconstruct exactly our universe. Level-indexed repair v0.1 is the official OPH reference law: one local rule at every size. A home with more than one unit pays one unit through the door its hand points at, moves the hand to the next of its three doors and hands over every record it holds. The payer writes a debit, the receiver writes a credit and advances its own clock, and no record is ever revised. With finite funding and a path from every home to a collector the payments end, and the final stocks, hands and payment counts through every door are the same for every order of work. An observer's clock is its own count of credits. The [executable-model paper](../../paper/executable_observer_construction.pdf) states the rule, its proofs, its supplied pieces and the standing of every requirement row, and its settled spheres are [public with their data](https://floatingpragma.ai/experiments/). The scorecard grades every OpenWave row locally. Stability (OW-04) is solved for one extra unit released on a measured background, which stays one localized unit until a collector takes it.

### Experiment on level-indexed payments

[Signed returns](signed_returns/README.md) adds a balance to each comparison. Two listeners predict when a third receives a pulse. A fourth listener distinguishes one pulse from three with the same first readings. These reports belong to the experimental memory law. Proper time remains open. [Scorecard](signed_returns/SCORECARD.md)

### Earlier reference · Janus

[Janus](janus/README.md) was the reference candidate before level-indexed repair, and its package stays here for replay. One neighbour asks for a direction. The other checks its previous direction and the request against one private reference direction and sends both signs, and the questioner confirms or reverses the request. A qubit predicts the full new page on the twelve directions. A [direct calculation](janus/DIRECT.md) recovers the same signed journals as local repair. The [order and field tests](janus/FIELDS.md) give a curved 3+1D realization of the finite order and a classical field of arriving records. Early neighbour memory, the full quantum measurement rule and an excitation that moves after release remain open. [Scorecard](janus/SCORECARD.md)

The [archive](../archived_laws/README.md) preserves earlier laws, including the earlier reference candidates, with their scorecards and reproducible comparisons.

### Experiments on Janus

[Janus Exchange](janus_exchange/README.md) tests whether the next answer can move to another home after release. [Janus Pair](janus_pair/README.md) preserves one comparison through changes of question. [The price of protection](janus_pair/MIXTURE.md) is that a joint detector distinguishes preparations that give identical single replies. The protected sign has a classical transport law. Particle identity and proper duration remain open.

[The winding test](janus/WINDING.md) asks what the earlier reference law itself predicts. Eight observers identify the contact where two windings change. Their records admit different numbers of zeros between the two readings. The [four-author comparison](janus/BLOCK.md) tests what a complete journal can reveal about a joint preparation.

Three experimental rules change the answer or the memory it leaves. [Janus Balance](janus_balance/README.md) implements a joint question that the sharp rule cannot ask. [Janus Retain](janus_retain/README.md) tests how much of an input survives a partial answer. [Janus Transport](janus_transport/README.md) keeps a second response on every branch and gives exactly ten return orientations on native questions. Each has its own scorecard. No combination of their results establishes a clock or a particle on the earlier reference law.

[Janus Echo](janus_echo/README.md) uses local disagreement to orient three replies. Disjoint patches recover a hidden sign and compare [field phases](janus_echo/CLOCK.md). These periods have no calibration as proper time. [Scorecard](janus_echo/SCORECARD.md)

[Janus Carry](janus_carry/README.md) tests how an earlier disagreement changes a later signal. On a prepared screen four observers each receive a response earlier after a release at the preceding sender than after a separate release at the following one. For this detector the order excludes a reciprocal travel law with fixed endpoint delays. A relay with memory explains the records. [Scorecard](janus_carry/SCORECARD.md)

[Janus Interval](janus_interval/README.md) asks whether a disagreement can change two readings of duration together. A local change of questions gives the exact response of two short intervals in one long one. [Disjoint patches](janus_interval/PATCHES.md) can locate two releases from their turns. The settings explain the rate change. Proper time remains open. [Scorecard](janus_interval/SCORECARD.md)

[Janus Recall](janus_recall/README.md) tests how much one missing observer leaves in other books. [Janus Crossing](janus_crossing/README.md) changes the response by comparing two channels. A decoder fixed on single launches reads both launch signs from the books of [two receivers](janus_crossing/REGION.md) taken together. Each book alone is blind to both. If the share of sorted records is read as a relative area, the entropy of that joint reading scales like the leading statistical area term at three sorting depths by construction. The next term breaks the common calibration for sufficiently small balls. A physical area remains open. [Recall scorecard](janus_recall/SCORECARD.md) · [Crossing scorecard](janus_crossing/SCORECARD.md)

[Janus Cadence](janus_cadence/README.md) tests whether two field readings can slow together. They can on a prepared patch. Repeating the same samples at different rates fails on [overlapping patches](janus_cadence/OVERLAP.md) for a general launch. Three controlled comparisons let a sender separate a contact response from a detector wait. The extra count occurs after the packet arrives. Proper duration is open. [Scorecard](janus_cadence/SCORECARD.md)

The [Janus directional comparison](janus/split_reader/README.md) tests which answers an observer can predict from deliveries. [Janus Turn](janus_turn/README.md) tests what survives to a later reply. [Janus Scatter](janus_scatter/README.md) keeps a reversible sign record. In its [alternating control](janus_scatter/alternating/README.md) two groups predict six more arrivals from the first six. The signal travels over contacts. Physical distance, duration and particle identity remain open. [Turn scorecard](janus_turn/SCORECARD.md) · [Scatter scorecard](janus_scatter/SCORECARD.md)

[Janus Normals](janus_normals/README.md) tests whether home 8 can distinguish a reversal at home 0 from a measurement halfway through the exchange. The returned pages show a loss of contrast after the measurement. The orientation is supplied and elapsed time remains open. [Scorecard](janus_normals/SCORECARD.md)

## Criteria for one law

A law that assumes the Born rule or prescribes the quantum update after a measurement can test their consequences. It remains incomplete until it explains why those rules follow from repair. A programmed gauge action, a supplied metric and an imposed Einstein equation leave the corresponding derivations open. No current law closes all four chains on one construction.

Use the [same scorecard](SCORECARD.md) for every candidate. Once the joint OPH assessment closes, check all 31 [OpenWave criteria](REQUIREMENTS.md#how-openwave-is-assessed) on that law. Existing benchmark results retain their original scope.

## How we search

**Work backwards from a prediction before proposing a rule.** For example, what change in the return time of a signal would a particular observer infer from a source measured independently? Find the [paper argument and Lean inputs](REQUIREMENTS.md#one-list-for-every-candidate) for that prediction. Follow each input back to the first missing comparison.

Look for the simplest repair that supplies several of those comparisons together. Could the same exchange identify a quantum outcome, carry the measured current, mark a clock event and locate the source on a regional boundary? Derive what that exchange must preserve, what may change and what A3 leaves random. A proposed connection needs a proof that the readings refer to the same events and scales.

Use [the gravity example](REQUIREMENTS.md#gravity) to see how a finite implication can save an experiment. Test only the open premise, with a control that could distinguish a rival explanation. A complete chain earns its observable consequence on the proved domain, even below direct detector resolution.
