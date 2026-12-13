# How much does neutral order change the duration reading?

**Across all 164,592 eligible triples at both supplied fields, the even preparation averages below .762 and the odd above .912 radians per count of A.** Their difference on any matched panel exceeds .22044. A cut at .84 separates the two reference means. The comparison needs repeatable preparations. A single trial or an arbitrary input with a different lower position has no such guarantee.

[Twelve results](order_duration.json) · [Calculation](order_duration.py) · [Checks](test_order_duration.py) · [Charge records](neutral_order.json) · [Duration records](../consensus/lapse.json)

## Two measurements on fresh copies

Use the [same isolated H–A–B releases](neutral_order.md#one-local-question), alternating visits, field references 0 and −1, fixed exterior and parked faces. A counts continuing records from release, including waits. For example A,H,B can be 1442341204, 1442341236, 1442341207. The [archive](../slice202/long_13952.md) identifies the preparations. Both measurements are simulated follow-ups. The six groups use two settings each, counting each issuer once. Release 20261203-electric-seams-v1, Level 202 radius 13,952, seed 2026120202, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.

1. A reports whether it holds the lower after three or four counts. With the lower starting at the prescribed site, let L be the sharp launch and R interchange upper and vacancy. From the calibrated even and odd rates E and O on (L ± R)/√2, the [charge test](neutral_order.md#predict-the-earliest-contrast) gives odd weight w = (rate − E)/(O − E).
2. On independent copies the holders use the [random delay meter](../consensus/lapse.md#a-detector-independent-of-the-sweep-frequencies). It samples electric price and odd reciprocal exchange on the scheduled visits. P denotes the conserved component of the mean response to extending both visits equally. Its reference means are P₊ and P₋.

Interchanging upper and vacancy preserves the electric writes and commutes with both visits and their duration readings. On the span of L,R each parity has one direction. Thus **every** mixture or coherent input there predicts the mean (1−w)P₊ + wP₋. This does not recover relative phase between parity sectors. Sharp L and R and (L+iR)/√2 all predict their midpoint. On panel 00 that is .868732. Using the charge reading on (L+exp(iπ/3)R)/√2 instead predicts .813615. The [test](test_order_duration.py) compares all twelve predictions with a separate finite delay average of the native visits.

## Resolution and controls

In the zero-based duration bank let b be yes counts multiplied by scale s and divided by 2⁴⁰. The mirror column i for R is 5 if the lower starts at A. For a start at H it is 1 if A–B comes first and 2 otherwise. The test checks these indices against the [launch construction](../row_02/launch_floor.py). With j = 6 + 2(i−1), estimate

    P₊ = bⱼ,    sharp = (b₀ + bᵢ)/2,    P₋ = 2 sharp − P₊.

The unused phase setting bⱼ₊₁ checks the midpoint. The [same 99% simultaneous frequency event](../consensus/lapse.md#a-detector-independent-of-the-sweep-frequencies) with radius ε gives all three estimates radius 3sε + 5s(.17¹⁰ + 10⁻¹⁰) + 10⁻¹⁰ < .0000121. The three frequency errors add in P₋. Delay leakage enters once because the identity also holds for the common delayed operator before sampling. The receipt subtracts twice the radius from the estimated contrast.

If each charge frequency is within η = .0001 of the simulated value, the weight error is at most 2η/(|O−E|−2η). Multiply by the measured duration contrast and add the duration radius. The resulting allowance is below .00175 on every panel, assuming the specified calibrations. The charge tolerance is a requirement on a repeat measurement, separate from the simulated binomial sampling budget.

* **Earlier control.** At the first possible neutral meeting, the lower sits on the inactive leaf with probability r. This is one for an initial neutral visit, otherwise one minus A's count-one lower rate. Conditional on the meeting, the odd sign has probability w because no prior path interfered. In the other branch the active charged pair has odd probability 1/2. Electric costs agree between the references. Thus the initial two-visit mean differs by (π/4)r. The test checks this short comparison separately from the conserved reading.
* **Reverse priority.** For real symmetric visit generators, reversing their order takes sweep U to V = Uᵀ and initial two-visit mean D to V† conjugate(D) V. Projecting onto equal sweep phases gives conjugate(P). The same fixed-site inputs therefore have equal duration means since the restriction commuting with neutral interchange is real symmetric. Panels 00 and 10 have opposite sharp-minus-even charge contrasts despite this equality. Uncalibrated charge contrast alone cannot price a release.

The supplied coherent controls and energy convention matter. Adding a common constant to both generators shifts all duration means together and leaves charge probabilities and contrasts unchanged. [P alone gives incorrect returns](../consensus/lapse.md#why-p-cannot-run-the-clock). These are ensemble duration costs with no absolute rest mass inferred.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.order_duration"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_order_duration"
~~~
