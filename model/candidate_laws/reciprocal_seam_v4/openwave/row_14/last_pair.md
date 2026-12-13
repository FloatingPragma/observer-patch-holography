# Can two holders reject the separated preparation with one question?

**The last two holders ask whether one reports a lower and the other a vacancy.** On every tested positive launch the yes probability exceeds 9.85%. On every combination of the sixteen minimum-price splits introduced at either of two times it is below 8.77%. The same comparison works at either terminal age, with no pulse or colour analyser at the receiver. It separates the two families in repeated trials. An individual yes can come from either.

[Probabilities](last_pair.json) · [Split replay](last_pair.py) · [Integer checks](test_last_pair.py) · [Positive inputs](relative_profile.md) · [Which pulses can a split imitate?](split_pulse.md)

## The measurement

Use the same Level 202 path of twelve holders, radius 7,904, release 20261203-electric-seams-v1, manifest SHA-256 c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac. These are simulated follow-ups with zero exterior, parked faces, every enrolled visit and four matched continuing local counts per sweep. No intermediate measurement is needed.

* At count 0 use any coherent combination or mixture of the [three P launches](../row_13/escape.md#one-launch-and-one-release), with both mobile vacancies and the companion.
* In the control, at count 0 or 40 supply any coherent combination or mixture of the [sixteen two-vacancy splits](../row_13/escape.md#the-price-that-the-observers-can-certify). Each half has three alternating colours, one upper and one lower. Include its electric writes. Allow free exchange across the middle from that point on.
* At count 52 or 64, holders 1557806850 and 1557806862 compare the last two reports. Count one lower and one vacancy in either order. All other outcomes count as misses. Charge alone cannot distinguish a vacancy from an upper, so include occupancy. The terminal age and the choice between the two control starts can stay hidden. They can be mixed classically. This test assumes no coherent control of which stop was used.

The [pulse signs](pulse_range.md) were explored before choosing this comparison. A split can reproduce all three signs of one compact launch. The unfiltered yes rate at 64 is insensitive to the pulse itself by [causal reach](relative_pulse.md#why-the-sign-is-invisible-first). We can therefore omit the intervention and use the earlier charge data as an independent check on the calculation.

| Terminal count | Lower bound on P | Upper bound on split from 0 | Upper bound on split from 40 |
| --- | ---: | ---: | ---: |
| 52 | .10382 | .07022 | .03095 |
| 64 | .09859 | .06515 | .08762 |

These are bounds on the deposited frequencies. For each space use its individual columns and every equal pair with relative phase 1 or i. The columns follow the launch order or the sixteen site words in the receipt. The diagonal entries of the yes effect are the single-column rates. Subtract the mean of the two diagonals from the real-pair rate for the real part of the cross entry. For the imaginary-pair rate reverse that subtraction. The [test](test_last_pair.py) checks all leading minors of the shifted Hermitian matrices with integers. The P bank uses the last-two condition from the [nine-charge experiment](relative_profile.json) without its colour filter. For the splits propagate every column to elapsed counts 12, 24, 52 and 64. Combine the amplitudes before forming the pair rates.

If each rate including rounding has absolute error at most ε, an n-column matrix changes in operator norm by at most (1 + 2√2(n−1)) ε by row sums. At ε = 10⁻⁶ the P error is below .000007 and the split error below .000044. Hence the opening bounds, with a gap exceeding .0108. This is a sensitivity requirement. No enclosure of propagation errors or achieved sample precision is assumed.

## How much of an alternative history can be split?

Suppose a history gives terminal probability p ≥ a. Let q be the weight in the specified split space at the proposed checkpoint. This is the probability of passing that split question on a different copy. Keep every alternative coherent on the copy used for the last-pair test. Project a purification of its checkpoint preparation onto the split space and normalize it. For q positive the two purifications have overlap √q. The projected one gives probability r ≤ b under the **same** subsequent evolution and measurement. Cauchy on each binary outcome yields

    √q ≤ √(p r) + √((1−p)(1−r)),
    1−q ≥ (√(a(1−b)) − √(b(1−a)))²    for a > b.

The second inequality follows by taking the difference of the two angles arcsin √p and arcsin √r. The case q = 0 already satisfies it. For classical mixtures of checkpoints keep their shared label in the purification and use the worst bound over the allowed blocks. At a = .0985 and b = .0877 this leaves over .000345 outside the split space. A genuinely recorded split bit removes the cross term. Then p ≤ qb + 1−q requires over .0118 outside. At terminal count 52 alone, a = .1038 gives coherent lower bounds .00355 and .0226 for the count-0 and count-40 split hypotheses respectively, using b = .0703 and .031.

The exclusion concerns these particular minimum-price fragments and checkpoint times. It allows large split weights, other fragment layouts, separation between stops and later recapture. It supplies neither uninterrupted binding nor the mass of an identified body.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_14
.venv/bin/python -B -m "$p.last_pair" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_last_pair"
~~~
