# Can two returns at holder 40 predict both guides?

**Yes, conditional on the same short contact branch and the electric square.** Calibrate from two sharp frequencies of one negative charge at holder 40 in one background. The resulting intervals contain all **34** remaining home frequencies on the two paths. Counting six instead of seven local records per sweep on the long path misses every later stop. Ten sharp delivery rates on the five-label cell also agree. These are cross-checks on existing simulated measurements, not a blind prospective test.

[Calibration](one_calibration.py) · [Intervals](one_calibration.json) · [Independent controls](test_one_calibration.py) · [Two-background comparison](alias_transfer.md) · [End sign](end_sign.md)

## Which records fix the prediction?

Use [the 25 holders on Level 1](STAGGERED.md) and the [2,049 holders on the Level 202 guide](GUIDE.md) of release `20261203-electric-seams-v1`. Level 1 has manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3` and radius 13,952 has `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The measured paths and priorities set the schedules. The launches, exterior fields and terminal experiments are supplied on fresh copies. Each observer counts continuing records from release, including waits. There is no common origin of time between the spheres.

Only two inputs enter the fit. With alternating references −1 and −2, holder 40 records whether the lower returned after 6 and 12 counts. The predicted yes counts are 17,594,548,310,920 and 4,686,974,366,691 in 2⁴⁶ attempts each. The common-parameter hypothesis is a positive exchange g and a price χ times the square of the cut reading in thirds. For a lower, changing one prefix by +3 changes the price by (6f+9)χ. Thus the magnitude D at f=−1 triples at f=0. Neither numerical coefficient is inserted into the inversion.

| Observer | Reference f | Counts at the reported stop | Predicted home probability | Simulated rate |
|---|---:|---:|---:|---:|
| 1375516541 | −1 | 77 | .021491 to .024858 | .0231735 |
| 1375516541 | 0 | 77 | .931398 to .941475 | .9364670 |

The short path contributes ten unused returns in the first background and twelve in the second. The long path contributes six per background at sweeps 1, 2, 3, 7, 11 and 22. One sweep there takes seven counts because the priorities differ. Replacing 7D by 6D leaves the first return unchanged and fails all five later checks in each background. Exchanging the backgrounds fails all twelve checks.

## Why only one folded angle survives

Write p for the probability of crossing an isolated active contact, A = 1−p, B = 2pA. The [two-return calculation](STAGGERED.md#from-sharp-returns-to-the-transfer-rule) gives

    r₁ = A²,    r₂ = r₁² + B² − 2r₁B cos(2β).

Take the folded b = acos(cos(2β))/2. On the assumed branch w = √(g²+D²/4) < π/2 for both settings, put t = |θ|. Then |β| = 2(D+t). The measured crossing fixes α = asin √p ≤ g since √p = g sin(w)/w ≤ sin(g). The second setting's bound on w implies

    D ≤ (2/3) √[(π/2)²−α²].
    sin t = D sin w / (2w √A) ≤ D sin α / (2α √A).

Over the two measured intervals this gives |β| < 3.045. The first competing angle π−b is above 3.050. Hence |β| = b. This uses the branch assumption at the second setting **without its measurements**. Without that assumption one can fit the two rates with g ≈ .824795, D ≈ .927940. The second w then reaches 1.61793 and the first return there would be .54863 instead of about .25030.

Use [the monotone inversion](alias_transfer.md) to recover the intervals

    .78539788 < g < .78539842,
    .00925858 < |χ| < .00926004.

The electric sign remains free on these return probabilities. The [end comparison](end_sign.md) uses another reading. A separate [two-background analysis](alias_transfer.md) can instead test common exchange without using the factor of three.

## Transferring the contact to other clocks

For each f propagate the contact intervals through the same p and β formulas. On this branch √p increases with g and decreases with D. At fixed D both g/w and sin w increase with g. At fixed g the sinc decreases with w. The magnitude of θ increases with both parameters since tan w/w increases. These give endpoint bounds.

For the uniform background [priority reduction](GUIDE.md) each interior holder pays the slope once per count, so the tilt is 7D. Use the finite alternating rotations with no impulse. For the staggered interior use the sharp home recurrence through sweep 12. Evaluate at the midpoint of p and the midpoint phase. With Δ denoting interval width, a two-rotation sweep costs at most Δα in amplitude error. The staggered phase contributes Δβ/2 per sweep. The uniform tilt at step j acts on a radius at most 2j, hence through n sweeps the cumulative extra error is at most n(n−1)Δ(7D)/2. A normalized pure-vector error bounds the difference in yes probabilities by the trace-distance inequality. The numerical padding is 10⁻¹¹ on forecasts. As in the guide study, use a simultaneous 99% Hoeffding budget covering up to 64 binary settings including sampling roundoff. The 36 home readings fit this count. This is a conditional sampling budget without laboratory systematics or a formal floating-point enclosure.

The same inferred contact predicts compensated guide inertias 2.0001331–2.0001354 and 2.0012068–2.0012094 sweeps per squared cell. Both overlap the separate estimates from six stops with calibrated pulses. The first path's curvature and the long guide's curvature answer different preparation questions.

## A connection to the gauge comparison

At [0 and 16](../onset/gauge_route.md) the calibrated link changes from zero to −q. Assume the same exchange acts on each of the five single labels. Subtract a scalar from the two-location generator. With w² = g²+(q²χ/2)² the arrival probability after n visits is g² sin²(nw)/w². Evaluating at the midpoints costs at most n(Δg/2 + q²Δ|χ|/4) in probability by the unitary difference bound. The ten sharp rates for n = 1,2 fall inside. For example the lower's second arrival is predicted between .997181 and .997196, with registered value .99718856.

The noisy rival passes those same ten tests. Its stay interference fails the original phase comparison. These independent sharp checks constrain the shared exchange and electric price. They cannot replace the coherent reference or the [gauge argument](../../GAUGE.md). A common price per lower still cancels in all the charged trials. No absolute mass, MeV calibration or identity of the lower follows.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$p.one_calibration" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_one_calibration"
~~~

Omit `--mounted` to use the deposited paths.
