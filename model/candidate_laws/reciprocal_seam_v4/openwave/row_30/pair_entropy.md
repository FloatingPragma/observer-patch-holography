# What information does the pair entropy measure?

**Keeping the empty outcome separate from the even outcome changes the inference.** On ten holders the full pair report measures the change in occupation to first order. Recording only the odd sign gives an entropy response proportional to the weighted duration response. The holders can vary those two readings independently. In particular, one preparation changes the full entropy with no first-order change in the weighted duration.

[Predicted reports](pair_entropy.json) · [Replay](pair_entropy.py) · [Exact calculation](test_pair_entropy_exact.py) · [Finite precision](test_pair_entropy.py) · [Weighted comparison](ball_duration.md) · [Regional entropy and stress](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L263)

## A common launch and two ways of keeping the result

Use [the ten holders from 1207 to 1237](ball_duration.md#what-each-link-measures) on Level 4, seed 2026120113, release 20261203-electric-seams-v1, manifest SHA-256 c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6. Number them 1 through 10 in path order. Supply one upper among vacancies, zero field and fixed exterior. The contacts and end waits follow the registered visits. These are simulated follow-ups on that wiring.

Use a mixed source with no copy of the individual choice in the outcome register. Choose the normalized sum and difference of placements 1 and 10 with probabilities .1+s and .1−s. Do likewise with placements 2 and 9 at .1+t and .1−t. Give each of the other six sharp placements probability .1. This preserves all sharp launch frequencies. Recording the chosen end inside either superposition would erase the corresponding variation.

Compare one sweep with a hold at the calibrated port F = (I+iU)/2. Choose link j with probability [16−(j−5)²]/84 for j = 1,…,9. Use the same independent delay as in the [duration experiment](end_duration.md#what-two-ends-can-compare). Each observer counts continuing records, including waits. At the selected link's own visit, just before it acts, retain one complete answer.

1. The port failed.
2. It passed and both holders report vacancy.
3. It passed and the upper is in the even combination on this pair.
4. It passed and the upper is in the odd combination.

The last two are coherent sign tests inside the occupied subspace. The joint frequencies also follow from the compatible probabilities of presence and odd sign on separate copies. Keep the link and delay as settings. Include failures in the denominator. For a second register pool the first three answers. Both use the same preparations and presence and exchange-sign comparisons.

## An exact two-direction test

At s=t=0 the successful part is FF†/10. This commutes with both visits since FF† is a linear combination of the identity and the sum of the matching permutation cycle and its inverse. The cycle connects no two neighbours on a positive-weight link. The four reference probabilities on each such link, at every delay, are (10,24,3,3)/40.

For the conserved projection, averaging the records over the chosen link gives

    p(s,t) = (10,24,3,3)/40
             + [s (0,−71,76,−5) + t (0,−51,66,−15)]/4200.

The [integer check](test_pair_entropy_exact.py) forms the two visits from the individual permutations. Project each of the three filtered inputs onto the commuting space using the Gram matrix of the first ten sweep powers and their i multiples. The exact inverse certifies the dimension. For second-visit links carry the projection through the first visit. Read pair occupancy by adding the two diagonal entries. Add or subtract twice their real coherence and divide by two to resolve even and odd. This gives the displayed columns without numerical differentiation.

Take entropy in nats conditional on the selected setting. The first variation is the mean of the measured probability changes weighted by minus log reference probability. Since the reference is the same at every retained setting, averaging the derivatives before that weighting gives the same answer. Finite-amplitude entropies need not agree after pooling. With g = π/4 the direct comparison is

    δS_full   = ln 8 · (71s+51t)/4200,
    δduration = g · (−5s−15t)/4200,
    δS_binary = ln(37/3) · δduration/g.

The coefficients refer to one random link per original attempt. Multiplying by 21/4 recovers the convention of summing the nine weighted readings. Here s,t denote direction components.

| Direction (s,t) | Full entropy slope | Duration slope in radians per count | Binary entropy slope |
| --- | ---: | ---: | ---: |
| (1,0) | .03515246 | −.00093500 | −.00299084 |
| (0,1) | .02525036 | −.00280499 | −.00897252 |
| (1,−1/3) | .02673568 | 0 | 0 |
| (51/71,−1) | 0 | .00213338 | .00682417 |

**Precision and controls.** Take the two opposite preparations at ±.09 times each direction and measure frequencies. Divide their differences by .18. This recovers the derivatives exactly for the probabilities, which are affine in the preparation. Apply the reference log weights to those differences. The [delay bound](end_duration.md#what-two-ends-can-compare) gives a residual below 10⁻¹² per derivative from the finite stop distribution. Each nonconstant report effect has Frobenius norm at most √10 and each filtered direction has norm at most 2. At absolute errors 10⁻⁵ per weighted frequency, each inferred probability derivative costs at most .000112 including this delay error. The [five possible groupings](pair_coarsening.md) give separate entropy error bounds, including uncertainty in the reference probabilities. The determinant magnitude for the vacant and odd rows is 810/4200². Even the worst first-order plus quadratic determinant error is smaller. This assumes the specified reference and calibration. An unread sharp mark at release makes both directional columns zero.

## Implication for a spacetime action

The weighted presence and odd comparisons are linearly independent on this family. In a proposed linear combination of just these two readings, matching the full entropy slope forces the presence coefficient to ln 8 and the odd coefficient to zero. Keeping only the odd bit would instead suggest a duration calibration. The full test excludes a single conversion between that duration and this entropy, even allowing either sign.

The [regional G2 premise](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L278) needs the stress independently fixed by matter propagation and work on the same proper region. These results concern a declared outcome register on a weighted sample of pairs. They do not identify that register with a physical ball, its occupation with stress, the index weights with surveyed radii or the delayed response with a physical lapse. G3 conservation, fixed-volume area, normalization and the [tensor implications](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) require their own premises. The test specifies a way to distinguish proposed identifications without resolving a gravitational pull.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -m "$p.pair_entropy" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_entropy" "$p.test_pair_entropy_exact"
~~~
