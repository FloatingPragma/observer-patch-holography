# Does the cheapest active charge change another pair’s price?

**[Do different frequency bands need different charge strengths?](../ordinary_scale/README.md)** Nine ordinary openings give 512 charge patterns. Among trials with no radiation in the selected band, 25 of 28 transfer pairs reverse their apparent association between bands. The waves add before the detector registers silence. Radiation and work comparisons recover unit strength on all 26 measured lines. A weakened source and a lossy detector can agree on silence and disagree on work. Intrinsic running remains open.

**The lowest field work allowing an ordinary strict opening is 0.202918707442 on the Level 1 chart.** Four charge placements attain it. Their independent stationary readings predict which two of four later signals fall below half strength at a common time resolution. A second pair sees that signed signal in its own exchange bill **only when the first pair coherently reverses its opening**. Without the reversal the ordinary opening gives exactly half the change of a sharp transfer, at every delay. The known transfer probability is one half.

[Calculated bills](result.json) · [Producer](study.py) · [Independent checks](test_dynamic.py) · [OW23 chain](../../solutions/row_23.md#the-chain)

## Finding the first allowed opening

Observer 0’s complete Level 1 chart comes from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The chart is archived. These preparations, services and later readings are simulations on fresh copies. Work uses [c2–c6](../../../SPEC.md#declared-construction), zero magnetic centre and the common transverse vacuum. Use sharp charges in thirds, balanced on the chart. Compare the work immediately before a service known to be eligible. This is a support threshold. Mixing in cheaper inactive trials can lower the mean.

The [stationary census](../charged_standard/README.md#which-standards-can-the-observers-compare) gives least work 1/6 at each of 53 stars. A centre with −3 has three neighbours of +1. Even with a double at the centre there is no adjacent vacancy, so an ordinary opening cannot start. Two or more negative holders already cost at least 1/3. A centre of degree two or less costs at least 1/4.

For a trivalent centre h let L be the chart Laplacian, G its inverse on balanced sums and eᵢ a unit at i. Relative to the star write q = −L eₕ + δ. Its minimum work is (3 + δᵀGδ)/18 because δₕ = 0. Moving two or more colours gives δᵀGδ ≥ 4/6 by L ≤ 6I. Moving one costs a resistance in the numerator. Of 3,160 pairs the unique cheapest is 37–78 with R = 0.652536734. This proves the first possible active price (3+R)/18. Remove the colour from neighbour x to the other end of this cheapest pair. Put a vacancy at x and a double at h. Four centres admit this. The independent test checks every one-negative assignment directly.

**A gap need not be an allowed transition.** Every term of all 49 primary columns preserves each holder’s charge modulo three. In particular none moves a colour. The field step preserves every outward sum. Products, linear combinations and intermediate sums over histories with these operations remain block diagonal in those residues. This excludes even an intermediate excursion from the cheapest star to a cheapest active pattern through those operations. A booked colour swap breaks that restriction. The price difference R/18 is a preparation difference. No barrier-crossing rate follows.

## A prediction for a second observer

Leave all other holders as upper singles. Choose the balanced gradient and admit the strict service. Include both coin values and both charge locations. The moved output has charges r = q + 3(eₕ−eₓ). Its steady price relative to q predicts a beat

    g = (rᵀGr − qᵀGq)/108  radians per continuing record.

The factor comes from the declared stationary phase convention. A prompt change in flux can also launch radiation. The moved output need not have only its steady price. For a reversal control begin with a double at x and vacancy at h, charges r and their own stationary gradient. This is a different, dearer launch. The same transfer reversed has beat −g.

At a disjoint contact a→b, a colour in the original preparation exchanges with a neutral upper. Of such contacts choose the largest absolute one-step response from the chart, breaking ties lexicographically. The visitor pays the change in the conserved field square divided by 18. With face field B, boundary C and electric reading E the bill is (1−2Zₐᵦ)/18 for Z = E−CB/6. This follows by differencing the [whole square](../../row_13/gradient_release/README.md), including the magnetic cross term. No new compensating charge or selected service outcome enters the visitor’s preparation.

On fresh copies replace the double and vacancy by lower and upper with the same charges. Use either no opening or one full swap. The latter gives a sharp transfer of three. Write D for that bill minus its idle reference after one record in the forward direction. The chart predicts D = (C A⁻¹ Cᵀ)ᵤₑ/54, taking source e and visitor u oriented as above and A the face areas. Reversing the source reverses this sign.

| Opening h→x | Visitor a→b | g | D | Sum of signed bill differences at 0.0125 | Normalized response |
|---|---|---:|---:|---:|---:|
| 9→37 | 6→20 | .010154 | −.022222 | −.010532 | .397531 |
| 20→78 | 6→9 | .014471 | −.022222 | −.010661 | .572663 |
| 39→37 | 36→10 | .010800 | −.018519 | −.008890 | .427419 |
| 79→78 | 37→39 | .014982 | +.018519 | +.008834 | .589542 |

### Without a later reversal

Let n records pass and make the visitor exchange one record later. No further service or booking acts in the interval. Both products are singles. The incident transfer is zero or three with equal probabilities and the two outcomes retain distinct stock labels. The visitor bill is linear in Z and the field evolution is linear. Thus

    2 (ordinary bill − idle bill) = sharp bill − idle bill.

This holds separately for each direction, every delay, and any matched average of delays. The difference on the right exceeds 0.039 in magnitude in every reported window. Pure propagation changes it with resolution. The inferred strength relative to the sharp calibration stays one.

The same exclusion applies to electric response through hidden charge alternatives on this free interval. In a fixed stock word all linear electric observables equal a stationary number plus the same free linear oscillator observables. They have zero matrix elements between different charge words. Their unequal-time commutators are scalars independent of the word, hence averaging or maintaining coherence among any of the words cannot add a charged line to the retarded electric response. The commutator fixes the change from a linear probe exactly because the next nested commutator vanishes. This argument covers stationary and radiating words, with any common clock and chart in this construction. It does not describe arbitrary matter-changing probes. A common change to both sharp and ordinary calibration would also need an independent field check.

### With a single coherent reversal

For a sensitivity control the original pair applies the [c1 inverse](../../row_04/capture/PROOF.md#all-locally-corrected-flags) at record n after turning its moved word by −i or +i on matched copies. Keep all flags and hold the restored blanks closed. The visitor pays at n+1 as before. Nothing acts between opening and the chosen appointment. The inverse is commissioned apparatus. It converts an already accumulated phase into a change of current.

Let σ be +1 for the forward launch, −1 in reverse. Write aⱼ for the calibrated transverse displacement of the forward sharp swap on line j, P = Σ|aⱼ|² and φⱼ for the free line angles. The [single-write calculation](../../row_04/capture/PROOF.md#calculating-the-comparison-twice) gives

    zσ(n) = exp(−iσng) f(n),
    f(n) = exp[Σ |aⱼ|² (exp(−inφⱼ)−1)].

For mask m, blank has probability (1+Re(m zσ))/2. Half the nonblank probability remains on move. Relative to leaving the pair alone, the mean extra current in units of the forward sharp transfer is σ times the change from 1/2 in that moved probability. In the dressed basis the inverse preserves the electric reading with the location-dependent write subtracted, and it preserves the magnetic reading. Adding back the output write gives the stated current rule even with radiation entangled with the pair. Therefore the visitor’s difference between −i and +i bills is −σD Im(zσ)/2. Sum both directions and divide by D to get

    Y(n) = sin(ng) Re f(n).

The phase is read in **the second pair’s bill**. A permanent copy of the location before the reversal kills this difference, while leaving the sharp distribution unchanged. Thus a positive reading needs a coherent conversion at the source in this experiment. The direct opening shows no such conversion.

## Can a charged beat predict the change of scale?

Draw n from 1 to 4096 with weights proportional to exp(−sn) on the continuing record clocks. Use the same distribution on all copies at each s. The table uses s = 0.0125 per record. These scales resolve time, with no conversion to momentum. Report Σ exp(−sn) Y(n) divided by B₀ = exp(−P) cot(g/2)/2. Here exp(−P) is the empty-radiation probability of a sharp transfer on vacuum. B₀ is the zero-rate Abel limit of the radiation-free line alone, not a measurement of a static interaction.

The prediction from that line alone is (1−cos g)/(cosh s−cos g). To see the accuracy, expand f in the number of emitted quanta. The sine sum at angle t is sin t / [2(cosh s−cos t)]. For one through five quanta the shifted angles ±g+Σφⱼ lie at least 0.349 radians from a full turn, since 0.366 < φⱼ < 1.009. Each sum has magnitude below 2.85. Their combined error after dividing by B₀ is at most 2.85(exp(P)−1)·2 tan(g/2). For six or more use the absolute geometric sum below 200 times the Poisson tail, divided by B₀. Truncating the original Y at 4096 adds at most 200 exp(−4096s)/B₀. With P < .04, g < .016 and s ≥ .005 these errors together are below .002. The calculated discrepancies on all 20 windows are below .000027. This predicts opposite sides of half at the common rate without fitting either the receiver or a line frequency. The placements and rates are exploratory.

With absolute error ε on each window-mean bill, the four-bill sum costs at most 4ε and the direct check at most 4ε. At ε = 10⁻⁵ and exact calibrations, the normalized error at 0.0125 is below .003 because the weight sum is below 80, |D| ≥ 1/54 and B₀ > 60. No sample precision is claimed.

**OW23.** This answers how the first available charge patterns can change a later bill in a controlled measurement. They share an initial work threshold but have different beats. The response depends on the receiver procedure at the opening. The [physical interaction premise](../../solutions/row_23.md#the-premises) remains open. This study identifies neither a lightest charged mass nor intrinsic running.

## Replay

From the research root omit `--mounted` for the bundled chart.

~~~sh
m=model.candidate_laws.reciprocal_seam.openwave.row_23.dynamic_scale
.venv/bin/python -B -W error -m "$m.study" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_dynamic"
~~~

In the receipt, samples and window means list forward then reverse. Within each row the seven bills are ordinary, sharp, idle, inverse −i, inverse +i and the two marked inverses in that order. Divide bills, calibration, phase, empty probability, predicted and observed response by `unit`. Divide window rates by `rate_unit`. Work, resistance and gap are exact rational strings. Independent tests use direct seam recurrence, differences of the full squares, a three-column inverse and a separate price census.
