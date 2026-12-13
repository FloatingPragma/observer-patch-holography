# What does it cost to put the whole signal outside seven holders?

**The moving launch costs .178049 on the mean of the seven registered generators. Every wholly separated preparation costs more than .182592 on the same comparison.** A separated example costs .182858. At every later stop through count 84 a mixture of separated examples can match the mean price taken alone. A second comparison using electric readings and selected exchange signs excludes all wholly separated preparations at every one of those stops.

[Calculation](split.py) · [Receipt](split.json) · [Independent checks](test_split.py) · [Launch](README.md) · [Two-end comparison](joint.md) · [Registered comparisons](../../SPEC.md#switching-contacts)

## Which separation?

Use the [2,049-holder guide](../slice202/guide.json) from Level 202, radius 13,952, seed 2026120202, release `20261203-electric-seams-v1`. The [manifest](../slice202/receipts/level202-r13952/manifest.json) has SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. The guide has SHA-256 `03da570cecff0870e8c4b8ed02ee70b4f415cac409acfd4016a63592fd3b1ac3`. Use the archived priorities with all guide links enrolled, zero exterior and one each of singles 1, 2, 3 and 5. All other holders report vacancies. Each observer counts its continuing records from an aligned release, waits included. These are simulated follow-ups with supplied preparations and calibrated full-exchange sign meters.

Let P be the probability that the four signed reports fit in **some** seven consecutive holders. A wholly separated input has P = 0. It can place the gap anywhere, distribute the extra length over several gaps, reorder the tags and combine these alternatives coherently. Require the two guide end holders vacant at the comparison, so that every extreme stock can exchange outward. The studied flight lies inside indices 997–1056. No cut at that smaller interval is made. The threshold is specific to this aperture. It does not test every disconnection or classify asymptotic decay products.

The holders compare terminal readings on fresh copies at the same count. Write C for the sum of mean squared electric readings in thirds, O for the sum of odd probabilities of the full exchanges including electric writes, g = π/4. The seven matchings cover each guide link once. Thus their mean price is

    H̄ = C/108 + (2g/7) O.

Use this as a common comparison at one stop. The ordered release never evolves under the mean generator. The threshold concerns preparations supported wholly on separated outcomes before measurement. No bound on the price conditional on postselecting a separated shot is used.

## An independent bracket on the price

Write a,b,c for consecutive distances among the four stocks, D = a+b+c, r = 0,1,2,3 for the lower's rank. Use the [prefix identity](README.md#what-the-electric-readings-alone-constrain) to price each reply.

    C(a,b,c,r) = a + 4b + c + 8(a [r=0] + c [r=3]).

For each tuple collect all amplitudes with those spacings and rank into a vector over translations and positive names. Let f be its norm. A move to a vacancy or a swap of the lower with an adjacent colour carries one vector into the coordinates of another by a relabelling and possible translation. Extend by zero beyond the guide. Vacant end holders ensure that both outward moves are paid. The contribution to 2O from each connected pair of tuples is at least (fᵢ−fⱼ)² by the reverse triangle inequality. Dropping colour-only terms is safe since each is nonnegative. This works before any measurement of spacings and extends by linearity to mixtures.

Connect tuples by every one-site vacancy move and every exchange of the lower with an adjacent positive. Use D ≤ 18, discarding edges to larger D. Beyond this cut C ≥ 22 by itself. Keep the edges from D = 7 to 6 even when imposing f = 0 on D < 7. With L the graph Laplacian, the lower comparison on separated inputs is C + 12.11 L in units of 1/108, since 108g/7 > 12.11. Its certified lower bound is **19.72**.

An explicit separated trial brackets the minimum from above. Use all tuples with 7 ≤ D ≤ 18, equal positive permutations, and leftmost index 511+i with triangular amplitude min(i,1024−i) for i from 1 to 1023. The [code](split.py) chooses integer relative amplitudes by rounding a lowest vector. A move of the leftmost stock multiplies the cross term by the normalized one-step overlap of the triangular profile. Restore two outward exits per tuple at D = 18. The integer quadratic sums with 108g/7 < 97/8 certify an upper bound of **19.78**. The actual electric term is .144684 and O = .170117. Thus

    19.72/108 < minimum separated H̄ < 19.78/108.

At release the [thirteen-site symmetric launch](README.md#choosing-a-launch-without-fitting-the-flight) with phase π/8 per occupied site clears the lower bound by more than .00454. An absolute error of .002 on its mean price preserves the comparison. It reaches .296686 at count four and .257386 at count 84. A sharp separated control on indices 1019, 1020, 1021, 1026, lower second, colours symmetric, gives C = 10 and O = 3. The price of the low separated trial and this sharp control bracket **every** measured H̄ after launch. Interpolating their probabilities can match each such reading separately. This does not produce a single release matching the time series.

## A test that works through the switches

On a separate copy for each pair, measure the other charges and the unordered pair, preserving the two orientations of the tested exchange. Count an odd sign only if at least one orientation permits D ≥ 7. Let G be the sum of these joint probabilities over links, with all attempts retained. Use the score

    W = C + 8 G.

This is a diagnostic weight. It reduces the contribution of exchange relative to the registered price. It was chosen after exploring the flight and is fixed for all preparations and stops. The inference uses the sum of link squares and the selected signs. It needs no direct count of successful seven-holder outcomes.

Retain edges with at least one endpoint D ≥ 7 in L. The same norm argument now bounds W from below by C + 4 L. The [integer checks](split.py) give two inequalities.

    P = 0   implies   W > 15.93.
    For all inputs    W + 12 P ≥ 15.33.

For the second inequality include all D ≤ 18 and add 12 to diagonal entries with D < 7. For all three lower bounds, multiply by 100 and subtract the proposed bound. Solve numerically for a positive vector, round to integers z and check that every entry of z and of the resulting matrix times z is strictly positive using integer arithmetic. Row absolute sums below 10⁶ and entries of z below 10¹¹ ensure the products fit signed 64-bit arithmetic. With nonpositive off-diagonals this proves positivity by strict diagonal dominance after multiplying both sides by diag(z).

| Preparation and count | H̄ | W | Lower bound on P | Direct P |
|---|---:|---:|---:|---:|
| Symmetric π/8, release | .178049 | 11.25585 | .33951 | .84129 |
| Symmetric π/8, 80 | 0.265653 | 14.73628 | .04947 | 0.75245 |
| Symmetric π/8, 84 | .257386 | 14.24532 | .09039 | .76514 |
| Alternating signs at the same amplitudes, release | .315177 | 11.51832 | .31764 | .84129 |
| Symmetric π, release | 1.097391 | 20.46502 | 0 | .84129 |

The largest W among all 85 symmetric π/8 stops is 14.736277 at count 80. Even an aggregate error of .1 in C and .01 in G leaves P above .034. The [direct measurement](joint.md) gives a much stronger minimum of .7110145 at count 31. The rapid control shows why failure of this score to certify compactness cannot establish breakup.

This is a finite comparison for the screened quartet. The price at release lies strictly below a certified separation threshold on the measured mean price. Switching can raise it, and the second comparison certifies some compact weight at each stop from independently prepared copies. No continuous history, conserved breakup energy, baryon identity or absolute rest mass follows. Any common price per stock shifts both sides of the launch comparison equally.

The tests enumerate every gap move independently, check the signed score on full labelled words for both colour symmetries and replay the integer inequalities. From the RER root run

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.charged_bound
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m "$m.split"
OPENBLAS_NUM_THREADS=1 .venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_split"
~~~
