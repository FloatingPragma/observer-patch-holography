# Can a single 243-answer measurement supply the absolute bulk entropy?

**With one survey length per proper count and the contact action as physical trace, no.** A pressure-matched launch requires a downward slope of 3.318905 nats per unit admixture at the third radius. Even a freely chosen 243-answer measurement has a maximum below 3.296176. The bound applies before testing area, fitting a coupling or looking for a force.

[Measured preparation](low_inner.md) · [Calculation](entropy_limit.py) · [Enclosures](entropy_limit.json) · [Lean proof](EntropyLimit.lean) · [Controls](test_entropy_limit.py) · [Independent blank test](blank_gain.md)

## 2a · A direction at constant measured pressure

Use the [correlated reference](contact_clock.md) on the Level 4 guide 291–290–481–483–480 with the same exterior. On fresh copies 290 and 483 each compare their colour before and after A. Their calibrated repeat probabilities give the outer and inner odd rates o and i. Both rates start at 1/3. Mix an unreported fraction t of [the low preparation](low_inner.md) into that reference. The low arm matches o and lowers i by d = .2373708705 to the displayed accuracy. The change in repeats is observable. A [control](low_inner.md) marking 480 shows why stationarity over subsequent visits matters.

The [stationary identity](stationary_pair.md) gives the following changes per unit t, ordered from 291 to 480,

    δE = −d (0,1,2,1,0),     δF = 0,     δS = 0.

The last two changes use sweep means. Here S denotes longitudinal pressure. On each matching the [exchange action](word_trace.md) above common electric offsets changes by −πd/2 radians. We compare infinitesimal variations about a faithful reference. A negative slope means a reduction of the recorded source relative to the reference. It does not assume negative absolute energy or the sign of an exterior mass density.

## 2b · Hypothesis being tested

Use c = ℏ = 1 and the [absolute scale test](stress_scale.md). Assign the five integrated contributions to signed positions jL, j = −2,…,2. Assume a common proper duration τ per continuing count, z = L/τ, with no extra stress on the tested variation. Suppose the exposure derivative reads the physical integrated energy minus pressure in units of τ. At zero pressure change the conversion is then π/8 per unit of guide energy, since the sum changes by −4d. Assume the regional entropy has the [ordinary ball normalization](../rest_reference/stress.md#can-a-local-slope-already-give-an-enclosed-energy) with negligible remainder at radius 3L. It requires

    δH₃ = π z (π/8) Σⱼ (9−j²) δEⱼ / 3 = −z (17π²/12) d.

The three nonzero contributions have weights 8, 18 and 8 in the numerator. This uses the spatial assignment and stress normalization explicitly. No measured area enters. Setting z = 1 identifies a one-link signal in a count with propagation at unit speed across a survey length. Counting records alone cannot fix z.

## A sharp constraint on any fixed detector

Let p be the distribution of the complete recorded answer at reference and q the distribution on the low launch. The same instrument on one unlabelled mixture gives (1−t)p+tq. Any finite sequence of operations and feedback using that one preparation qualifies if every outcome is kept and the reported alphabet has at most n answers. Condition on supplied settings of fixed probability before averaging. Remove bins with zero probability on both arms. A new occupied bin outside the reference support gives an infinite upward slope, irrelevant to the downward bound.

Take m = max pⱼ, attained at k. The entropy derivative in nats obeys

    −H′ = Σⱼ(qⱼ−pⱼ) ln pⱼ ≤ Σⱼ pⱼ ln(m/pⱼ).

For b ≥ 0 the maximum of x ln(m/x) − bx is m exp(−1−b). Apply this to every bin except k. The downward slope is at most

    b(1−m) + (n−1)m exp(−1−b) ≤ b      whenever b exp(1+b) ≥ n−1.

[The Lean calculation](EntropyLimit.lean) verifies this implication for finite probability tables. At equality in the budget use m = 1/(1+b), give each other bin b/[(1+b)(n−1)] and put the entire alternative on the largest bin. This attains the bound for abstract tables. The [numerical control](test_entropy_limit.py) differentiates their entropy directly and moves the alternative to a small cell to reverse the sign.

## Decision and scope

The [rational bounds](entropy_limit.json) enclose the slope required at z = 1 between 3.318905164 and 3.318905173, including rounding of the ideal source calibration. The sharp maximum for n = 243 lies between 3.29617501 and 3.29617502. The calculation uses alternating arctangent bounds for π and bounds the exponential series tail by a geometric series. The remaining discrepancy exceeds **.02273014 nats**. Any additional experimental, spatial and normalization allowances must fit inside that gap for this exclusion to hold. For 243 answers with no such errors the comparison requires z ≤ .993151313.

Even the most favourable abstract distribution at z = 1 needs at least **251** answers. Passing this count proves no realization on the guide. In particular, [the calibrated blank](blank_gain.md) gives a further constraint on how uneven their probabilities must be. The [source stress test](stress_scale.md) independently forces z = 1 if the same trace and site conversion also hold for X and Y against the symmetric branch with no transverse contribution.

The 243 limit refers to the specified single-visit register including both complete contacts and the waiting colour. A history can record more outcomes, a joint region can include other observers and an instrument can draw more samples. A weighted sum of many separately prepared entropies requires a physical derivation of that weighting. The argument leaves such constructions, a different metric variation, and a different survey-to-clock calibration open. It rules out a specific identification of [G2](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L254-L293). The conditional [equal-shell prediction](../row_27/equal_shells.md) for ratios remains distinct from the absolute normalization.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.entropy_limit"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_entropy_limit"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/EntropyLimit.lean)
~~~
