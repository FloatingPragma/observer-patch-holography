# Can a sharp release predict its own stationary beat?

**Four terminal probabilities in at most three local counts suffice on all 39 triples.** They determine the two signed displacement prices and the exchange rate on the short branch. The [stationary comparison](../rest_reference/README.md) then predicts a peak in B’s charge and occupancy record at both settings. No field label or electric coefficient enters that prediction.

[Calculation](origin.py) · [Readings](origin.json) · [Two-word checks](test_origin.py) · [Price inversion](inverse.md) · [Source](../slice202/long_13952.md)

Use the same Level 202 sharp releases, seed 2026120202, release 20261203-electric-seams-v1, manifest SHA-256 da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07. The two settings on each triple give twelve distinct histories. The simulation uses the source settings. The decoder sees only the contact order, initial charge location and terminal probabilities. These are calculated local follow-ups on fresh copies, with isolation, continuing records aligned from release and fixed exterior supplied. Observer 0 received the initial loads. Its journal contains no such subsequent releases.

## Two reports per link

For each contact A–leaf measure p, the probability that the leaf reports the negative lower, and o, the odd probability of the complete exchange including its electric write. Use separate copies. Odd on A–H and count three are added stops. The calculation cross-checks available stops against the deposited [terminal records](../slice202/long_13952.json).

Use the first two visits at A. In five triples A–B acts first with the lower at H. This neutral visit has zero transfer and gives no price. Keep its evolution, taking reports at counts two and three instead. These are the earliest visits with nonzero transfer on both links. Through the first neutral visit all reached words have the same electric price. Through the next visit B's charge is unchanged and A–B has yet to move any lower, so its price difference is still invisible.

Immediately before each selected visit the leaf's negative probability is its sharp initial value b and the odd probability is 1/2. At a previously untouched leaf its definite label is distinct from both others. In the exceptional third visit, separate the contribution with H still negative. A–B acted on that part once as a neutral exchange, conserving its odd probability of 1/2. The intervening stay at H multiplies both neutral orders by the same amplitude. In the remaining part the lower is at A, again giving odd probability 1/2.

With D defined as leaf price minus A price, every active pair conserves D p + 2g o. When the lower lies outside the pair, neither its leaf charge nor the active odd probability changes. Thus set

    q = (1/2 − o)/(p − b),     D = 2gq.

On the first informative visit every component contains the lower on the same endpoint. Its transfer probability is (g sin(w)/w)² for w² = g² + D²/4. With g positive and 0 < w < π/2 this gives

    g = asin(√(|p−b| (1+q²))) / √(1+q²).

Use this g for both contacts. [Both contacts together](branches.md) exclude every longer branch at the second setting for exact data with common g. At finite precision that exclusion needs an exposure bound. At the first setting an explicit rival agrees with all four probabilities and fails a third-count sign comparison. The first example at the original setting gives (p,o) = (.499698,.473490) at B and (.250000,.513263) at H. The recovered g is π/4 and (D_H,D_B) = (−1/12,1/12) in radians per count.

## From the reports to B's peak

In H,A,B order replace the electric diagonal by diag(D_H,0,D_B) throughout both visits. The omitted common price shifts both order sectors equally. Use the [even and odd reduction](../rest_reference/README.md) with the measured g, including 2g for the odd order when the lower misses a visit. Compare the lowest phases on the branch [−.5,2π−.5) after that common shift. This gives .862172 radians per sweep in the first example. For all twelve histories the difference matches the pre-existing gap within 10⁻¹² and its nearest Fourier bin is a peak in both 1,024-sweep windows. This is a consistency check on existing simulated histories. It assumes the same price during waits and the same g for neutral exchanges. The early reports alone do not test those assumptions.

[Mirroring](../slice202/intrinsic.md) both baseline fields by e ↦ −3−e preserves sharp charge probabilities and complements o. Every measured |p−b| exceeds .249 and every mirrored odd difference exceeds .0088. Absolute error below .0044 on each probability suffices to resolve these mirror pairs. This is a sign test only. The quoted gap agreement uses full computed probabilities.

## What fixes the field origin?

With the lower at A write e for each outward reading. A leaf transfer adds three. Under the pure quadratic convention D = χ(6e+9). A known unit decrement on A–B in just the first triple gives χ = (D_B − D′_B)/6 = 1/108. Inverting each price and adding three on H when it initially holds the lower recovers every starting label to numerical precision.

Without a calibrated step or χ, replacing e by 3e+3 and χ by χ/3 preserves both prices on each individual release. Even with a calibrated step, a shift e ↦ e+1 and an added linear term −2χ times the shifted reading preserve all relative prices. Thus the absolute labels depend on the electric convention. A common price per stock remains invisible. The measurement determines a relative stationary frequency and a finite response under a setting change. It supplies neither a creation energy nor a running threshold for [OW-23](../row_23/README.md).

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m "$m.origin"
.venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_origin"
~~~
