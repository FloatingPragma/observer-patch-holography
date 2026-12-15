# How late can H choose the reply?

**H can wait four writes before choosing the reply without changing any of the six contrasts.** Waiting one more write removes both return signals at D's original deadlines. Under a stationary clock hypothesis three endpoint comparisons bound reciprocal travel time by 3½ of D’s ticks. Including G tightens the bound to two. The same records allow arbitrarily short travel times.

[Calculation](delayed_reply.py) · [Exact contrasts](delayed_reply.json) · [Independent checks](test_delayed_reply.py) · [Original protocol](live_tags.md)

## 2a · Choose a private bit after the match

Use D 1549354381 and H 1549354375 on the [registered nine holders](../row_26/nine_markers.md). Release `20261203-electric-seams-v1`, run `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The contacts are archived. This is a simulated intervention on the same equal-charge preparation as [the two live tags](live_tags.md). Each observer counts continuing writes including waits. The release marks, independent random choices, private storage and local replacements between writes are supplied.

| D chooses tag or blank | H checks the tag | H chooses reply or blank | D checks the reply |
|---:|---:|---:|---:|
| 0 | 2 | 6 | 11 |
| 5 | 7 | 11 | 16 |

At its check H writes down whether the tag matched and puts in a uniform blank. At the later mark it privately chooses whether to enable a reply, independently even on a miss. Only an enabled match puts in the agreed independent return label. Retain every trial. Average the other message, including its receiver replacement. D still puts in a fresh blank after the first check. The unused message's label averages to a uniform colour on either outcome. The scored label uses the same ray at preparation and detection.

H has no contact between writes 2 and 7, or between 7 and 12. Its replacement can move past every intervening turn without changing the joint readout. The exact replay checks all six differences at all three starting odd frequencies and all three first-turn settings, including the reversed and incoherent controls. At the native central setting the two forward differences are each 1/6. D's two enable differences on blank sends are each 1/36. The extra differences on tagged sends are 25/2048 and 3/256. If H waits until **after** writes 7 and 12 to choose, all four return differences at 11 and 16 vanish. Both forward differences stay 1/6. These are population comparisons. Errors strictly below 1/72 per forward or blank-return contrast suffice to distinguish the causal signals from zero at this setting. No finite trial count is assumed.

## 2b · An upper bound without synchronizing clocks

Assume fixed endpoints and stationary reciprocal propagation. Let L be the shortest causal travel time in either direction in D units. A private choice can influence a remote answer only after at least L, with arbitrary additional nonnegative delays. On this short interval suppose D mark d has comparison time d and H mark h has comparison time αh+β, for some unknown α>0 and β common to the matched trials. This is a candidate clock correspondence. It does not identify equal write numbers as simultaneous.

The first two forward differences and the first blank-return difference give

    L ≤ 2α + β
    L ≤ 7α + β − 5
    L ≤ 11 − 6α − β.

Take 1/5 of the first and 4/5 of the second, then add the third. **2L ≤ 7**. Only the interpolation of H6 between H2 and H7 is needed for this step. With the second return too, eliminating β gives 2L ≤ min(11−4α, 16−9α, 6+α). If the directions have different stationary minima, the bound applies to their sum.

This is sharp for endpoint causal inequalities. At α=1 and β=3/2 all four elapsed times equal 7/2. No further private choice at D or H between writes can improve this bound on the same contact schedule. Every D→H influence must cross DG then GH, taking at least two record indices. H→D must cross GH then the next DG, taking at least five. The same clock correspondence therefore gives at least 7/2 to every possible leg. The [receipt](delayed_reply.json) checks all five starting residues.

Two legs alone cannot certify this bound with unknown affine clocks. For one in each direction the sum of available times is the D interval plus α times the H receipt mark minus α times the H reply mark. If the reply precedes receipt this can be arbitrarily large. Otherwise the earliest complete round trip spans at least eleven D writes, and α can approach zero. Two legs in one direction leave β free.

Smaller L works by allowing extra delays. The timing result supplies neither an optical calibration nor a source-dependent distance change. Records from G, or an independently justified turnaround or propagation model, would add constraints outside this endpoint test. The [two-clock release comparison](../row_26/clock_balance.md) needs a matched length response and clock gradient.

## A third clock tightens the ceiling to two

**2a.** Add G 1549354373 on fresh copies with the same GH source through the first GH contact. Each test keeps the preceding history. On blank sends, ask G at 7 about the first return label. H's private decision at 6 changes the match rate by 1/9. The forward match frequency is 1/3 and a turn sends half the tagged contrast to G. The fresh label is independent of G even conditional on the match. Averaging the local labels removes the commutator contribution.

In two other trials G privately leaves its colour alone or scrambles it at 5 or 10 by replacing it with a uniform colour. This preserves G's pooled local distribution and removes its correlations. At 6 or 11 D tests the original X sent six writes earlier. Use tag minus blank, with all other labels averaged. For the native central source the two contrasts are 1/24 and 1/16. Scrambling changes them to 0 and 1/24. That remaining signal at 11 explains why the **difference** is needed to demonstrate G's influence. Across all nine settings the smaller difference is at least 253/12288. Absolute errors below 1/100 in each contrast suffice to resolve both changes. None of these tests conditions on a successful echo.

**2b.** Assume the clocks and stationary causal travel minima apply across these fresh interventions, including G's private choice. Write Hᵢ and Gᵢ for their comparison times in D units. In addition to H's interpolation assume G₇ = (3G₅ + 2G₁₀)/5. The forward comparisons still give L ≤ H₆ − 4. The new ones give

    L_HG ≤ G₇ − H₆
    L_GD ≤ [3(6 − G₅) + 2(11 − G₁₀)]/5 = 8 − G₇.

If the shortest causal times obey the triangle inequality, L ≤ L_HG + L_GD. Adding yields **2L ≤ 4**. Unit rates and zero offsets realize all five legs with D–G and G–H times one each and D–H time two. No write-to-write influence on this tree can traverse more than one edge per write, so further private timing comparisons on these holders cannot improve this causal bound. A geometry or clock changed by the control itself would require a separate comparison. No light travel or proper length is identified here.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.delayed_reply` from the repository root.
