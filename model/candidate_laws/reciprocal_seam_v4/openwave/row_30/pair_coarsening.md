# Which pair reports track the duration?

**A register that keeps the odd answer distinct can track the duration to first order on both probes only if it pools the vacant and even answers.** There are two such ways to keep the record. Their inferred conversion factors differ even though every contact, preparation and delay is identical.

[Ten-holder experiment and source](pair_entropy.md) · [Exact probabilities](test_pair_entropy_exact.py) · [All partitions and error checks](test_pair_coarsening.py)

## Five ways to keep the answer

Use the [same neutral release](pair_entropy.md#a-common-launch-and-two-ways-of-keeping-the-result) from 1207 to 1237. On each original attempt the link reports failure F, both vacant V, occupied even E or occupied odd O. Apply a fixed deterministic grouping to this single answer, identical for every link and delay. Keep O distinguishable and count all attempts. These conditions allow exactly the five partitions below, up to names. The link and delay are settings. The individual choice within the source mixture is unreported.

At the reference the probabilities are (10,24,3,3)/40 on every sampled link. In the two preparation directions s and t the [exact projected slopes](pair_entropy.md#an-exact-two-direction-test) of occupancy h and odd rate o are

    h = (71,51)/4200,     o = (−5,−15)/4200.

The four probability slopes are 0, −h, h−o, o. These are variations per original attempt with one link drawn. The duration derivative per count is (π/4)o. For an outcome i let qᵢ be the total reference probability of the group containing i. Differentiating the entropy of the grouped record conditional on the settings gives

    dH = h ln(qᵥ/qₑ) + o ln(qₑ/qₒ).

| Groups kept separately | qᵥ/qₑ | qₑ/qₒ | Rank of dH and o |
| --- | ---: | ---: | ---: |
| F, V, E, O | 8 | 1 | 2 |
| FV, E, O | 34/3 | 1 | 2 |
| FE, V, O | 24/13 | 13/3 | 2 |
| F, VE, O | 1 | 9 | 1 |
| FVE, O | 1 | 37/3 | 1 |

The absolute determinant of h and o is 810/4200². For a scalar conversion the two groups containing V and E must therefore have equal reference mass. A group containing V already has at least .60, leaving at most .40 for a disjoint group. Hence V and E must be pooled. On the last two registers the proportionality follows from the odd frequency and constant failure rate alone. On the first three even a smooth function of this duration alone cannot supply both first derivatives at the reference.

## Allowing error in the reference too

Assume absolute error ε = 10⁻⁵ on each normalized four-way frequency at the reference and both signs of each basic preparation, before grouping. Keep the settings and apparatus calibrated. Use this tolerance on the conditional frequencies, or on the weighted frequencies when applying the common reference weights to the pooled slopes. The reference is shared by all retained settings. No independence between errors is needed.

The preparation step is .09. Differencing opposite arms gives error at most δ = ε/.09 + 10⁻¹² per slope, including the [finite delay allowance](pair_entropy.md#an-exact-two-direction-test). Each true directional derivative is the difference of two probability vectors from the corresponding pure launches, so its absolute sum is at most two. For a group of m original answers the reference error is at most mε and the true mass at least .075m. Thus each log weight changes by at most ε/(.075−ε).

Subtract the constant reference log weight ln(.075) from all four coefficients, using normalization. The odd coefficient vanishes and the other three have magnitude at most L = 2.52 since ln(37/3) < L. The entropy slope error per direction is bounded by

    b = 3Lδ + (2+4δ) ε/(.075−ε) < .001107.

The full four-answer report permits replacing 3L by ln 8 + ln(10/3), giving b < .000632. To test rank, bound the absolute sum of the two true entropy slopes by 142L/4200 from the formula above, and that of o by 20/4200. Expanding the two-by-two determinant gives

    |error in det(dH,o)| ≤ (142Lδ + 20b)/4200 + 2bδ < .000015.

Every rank-two magnitude is at least ln(24/13) × 810/4200² > .000027. All three exclusions therefore survive the allowed errors. The [test](test_pair_coarsening.py) bounds the arithmetic with rationals and replays each partition on the raw simulated reports. A finite tolerance alone cannot prove rank one. Those equalities use the exact probabilities.

## Physical scope

The [regional entropy convention](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L263) requires specifying the joint register and keeping its complementary outcomes. Pooling changes that register. These five cases cover deterministic groupings of one pair answer that retain the odd outcome. They leave other instruments, extra history records and setting-dependent groupings open. Neither rank-one conversion supplies [G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L278). That identification still requires independent material stress with its physical normalization on the same proper region and vacuum reference.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_pair_coarsening" "$p.test_pair_entropy_exact" "$p.test_pair_entropy"
~~~
