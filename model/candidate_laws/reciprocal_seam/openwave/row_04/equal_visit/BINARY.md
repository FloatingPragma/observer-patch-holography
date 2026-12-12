# Can one yes or no answer identify the travelling packet?

**The frequency sorter can be removed.** On the [equal visits](README.md) a calibrated receiver reports only whether its retained port was dark. Even using one reference power, the simulated readings give a probability above **95.19%** for exactly one quantum in the predicted packet and none elsewhere, conditional on a successful launch. A stopped field gives an upper bound below **88.59%** at count 13. A single late comparison is inconclusive.

[Plan](BINARY_DESIGN.md) · [Predictions](binary.json) · [Replay](binary.py) · [Independent number tests](test_binary.py) · [Scalar inequalities in Lean](Binary.lean)

## The comparison

Keep every trial and launch flag in [the original denominator](trials.json), including 369 bridges that never launch. Repeat the preparation on fresh copies. The two source owners agree which side reports the charge. The receivers set their reference **before** the terminal comparison from the difference of two separately calibrated sharp histories and its predicted free propagation on their matched record schedule. The receiver reads once on the selected copy. No subsequent observation can select a launch. These are predictions for new preparations on the four complete components of observer 0. The [receipt](binary.json) pins all four release manifests.

Combine every radiative input with a coherent reference through the same passive coupler of intensity transmission η = 15/16. Ignore the other output and ask whether *any* retained mode clicks. For retained reference intensity t the incoming reference carries mean number 16t. Choose a fresh uniform phase from twelve equally spaced phases. One power means one intensity with twelve phase choices. It still requires a known direction across the entire signal, the appropriate clock, uniform mixing, a calibrated coherent source, complete collection and an ideal detector. A single seam measuring its own field would be a different experiment.

## How to infer the incoming probability

Let p be the desired probability before the coupler. Write dₙ for the probability after attenuation alone of n quanta in the specified direction f and vacuum in all orthogonal directions. Events with an outside quantum do not contribute to dₙ. The comparison with the coherent reference measures the vacuum probability after displacement. Multiply the dark probability by exp(t) to obtain Q(t). With a continuous phase average the coherent expansion gives

    Q(t) = Σ dₙ tⁿ/n!.

For the twelve phases there are additional terms only between numbers differing by a positive multiple of twelve and their conjugates. Positivity bounds each coherence by the geometric mean of the two populations. For each separation m the sum of those geometric means is at most one by Cauchy. Since (n+m)! ≥ n! m! and t ≤ √2, bound tⁿ/n! by max(1,t). Summing the geometric majorant gives

    |Q(t) − Σ dₙ tⁿ/n!| ≤ E(t) = 2 max(1,t) u / (1−u),    u = t⁶/√(12!).

An incoming word with n quanta in f and k outside contributes nη(1−η)ⁿ⁺ᵏ⁻¹ to d₁ when n ≥ 1. The probability of that output is diagonal in these occupations after tracing the discarded port. Apart from (1,0), every coefficient is at most 2η(1−η). Hence

    η p ≤ d₁ ≤ η [p + (1−p)/8].

Invert these inequalities after bounding d₁. The receiver needs no model of the multiphoton tail. The [Lean file](Binary.lean) checks the scalar inversions. The optical expansion, loss coefficients, estimates and deployment of the receiver are separate arguments.

* **Three powers as planned.** In 4Q(½) − Q(1) − 3Q(0), the weights at 0, 1 and 2 quanta are respectively 0, 1 and 0. All later weights are negative. Subtract 0.0001 for phase leakage since 4E(½)+E(1) is smaller. For absolute dark-probability errors δ also subtract (4√e + e + 3)δ. This gives a lower bound on d₁.
* **Two powers, added after the plan.** At ½ all terms beyond one have weights at most ⅛. Thus d₁ ≥ [8(Q(½)−E(½)) − 7Q(0) − 1]/3. In the other direction d₁ ≤ 2[Q(½)+E(½)−Q(0)]. Use the adverse end of each error interval.
* **One power, also exploratory.** At t = √2 the vacuum and two-count weights coincide at one. Higher weights are smaller. Thus (Q(t)−E(t)−1)/(t−1) ≤ d₁ ≤ (Q(t)+E(t))/t. This distinguishes a reference-matched single from every mixture lacking it, even with the residual phase terms. One nonzero power is the smallest number within this family for the binary threshold decision. With zero reference alone, all single directions give identical dark probabilities. A power chosen without controlling the phase distribution does not satisfy the bound.

## What the receivers could resolve

[The calculation](binary.py) starts with coherent amplitudes a,b from the [two paths](PROOF.md). Write s for their common squared norm and L = a†b. Set A and B to the two complex projections on the chosen reference multiplied by √(ηt) and the conjugate of the phase. For each phase, the dark probability is

    exp(−ηs−t) [ (exp(2 Re A)+exp(2 Re B))/2
        − Re exp((1−η)(L−s)+conj(A)+B) ] / [1−Re exp(L−s)].

The cross term retains the overlap in the discarded output. A private mark removes it and replaces the denominator by one. An independent sum of number amplitudes grouped by residue modulo twelve reproduced the bounds. The controls use the same terminal receiver. A reference orthogonal to both histories gives an upper bound below 0.06% and a private path mark below 2.57% using two powers. Vacuum also gives less than 0.06%.

For example the Level 1 pair 37 and 78 returns dark probabilities 0.0601009240, 0.3132081046 and 0.3610608946. The table reports conservative incoming bounds over **8,605** launching contacts. The advancing direction and the signal rotate together, so the predicted readings are unchanged at each tested free wait. For the stopped comparison only the reference advances.

| Receiver | Absolute tolerance per probability | Lowest lower bound | Highest stopped upper bound at 13 | Sufficient successful copies per power for 99% interval coverage |
| --- | ---: | ---: | ---: | ---: |
| Three powers | 0.0001 | 95.729% | 82.888% | 319,846,483 |
| Two powers | 0.0001 | 95.770% | 82.888% | 299,573,228 |
| Two powers | 0.0015 | 94.621% | 83.679% | 1,331,437 |
| One power | 0.0001 | 95.191% | 88.589% | 264,915,869 |

The upper bound for three powers uses the first two. After one missed update 8,591 of the 8,605 still clear 94% on the planned lower bound, and none can be ruled out by the upper bound. At counts 13, 150, 151 and 1024 every stopped control is ruled out by both upper tests. This distinguishes continued propagation from stopping on these windows. Other paths with the same terminal packet and histories invisible to this apparatus remain indistinguishable.

These are theoretical probabilities with the displayed tolerances applied around them. The sample counts use the Bernoulli Hoeffding bound 2m exp(−2Nδ²) ≤ 0.01 for m powers and N independent successful copies at each power. Coverage applies to **one contact at one appointment**, with independently randomized phases. It gives no simultaneous guarantee across the charts and no guarantee that every realized interval clears the threshold. At a flag rate of 0.15%, even the relaxed two-power plan would need about 1.8 billion attempts in expectation. No such count bank was collected. The direct probability comparison still assumes a prepared radiative excitation and the declared calibration. Free material motion and a physical realization of the calibrated reference remain open.

Run from the repository root in the model environment.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_04.equal_visit
d=model/candidate_laws/reciprocal_seam/openwave/row_04/equal_visit
python -B -m "$m.binary"
python -B -m pytest -q "$d/test_binary.py"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Binary.lean")
~~~
