# Finite checks for Return Vote

[Repair](../README.md) · [A3 derivation](../A3.md) · [Quantum comparison](../QUANTUM.md)

From the repository root run

```sh
bash model/candidate_laws/return_vote/lean/check.sh
```

The [runner](check.sh) uses the pinned toolchain in [Lean](../../../../Lean/README.md), builds three repository dependencies and checks the local files. The final declarations print the axioms they depend on. Pass `--one-pass` to load Mathlib once and check the same declarations in one compilation unit. The default run also checks the imports between the local modules.

## Which comparisons the proofs cover

* [Meaning](Meaning.lean) constructs the [A2 interpretation](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L131) for partially visible records. Transport across two seams cancels the intermediate chart. Interpreting the carried values agrees with interpreting the original values and restricting to the destination. The charts and the identification of inherited addresses are inputs. The [physical turns](../CALIBRATION.md) require a separate actuator argument.
* [Corners](Corners.lean) models a finite set of feasible histories with positive probabilities. One view includes the complete journal. A fixed selection of addresses gives each other view. Each corner of degree $m$ receives an independent provisional certification flag with probability $(1+3^{1-m})/2^m$, independent of the prospective journal. A failed corner blanks all and only its own addresses. For every feasible reading, `ReturnVote.corner_ratio` proves that its provisional probability equals its live probability times the product of the flag probabilities of the **distinct** corners the view touches. This allows partial views of a corner.
* [Certified](Certified.lean) pushes the joint reference and candidate laws through the actual restrictions. [Return Vote projection](ReturnVoteProjection.lean) turns the probability ratio into an exact relative-entropy difference and proves strict minimality for positive view weights. Together they give `ReturnVote.cornerSpec`, an [A3 information projection](../../../../Lean/ObserverPatchHolography/CoreAxioms.lean#L163) over **all** probability laws on the feasible histories. The [written calculation](../A3.md) identifies the matching-ballot reference with this independent-flag construction after certification. The probability integral for the proposals, majority calculation and identification with the executable remain outside these Lean files.
* [Blind](Blind.lean) proves that the sum of a randomized reader’s two error probabilities is at least the overlap of the two input distributions. If a separately calibrated effect requires less error, `ReturnForecast.missing_target` rules out the [operational effect quotient](../../../../Lean/EventAlgebra/OperationalBornBridge.lean#L122) on that detector domain. The [pentagon calculation](../QUANTUM.md) identifies the distributions and target. A new comparison before the answer is committed changes the premise of the bound.

The transport and entropy arguments reuse finite constructions from [Rays](../../../archived_laws/rays/lean/). The distinct-corner calculation uses the release convention of Return Vote.
