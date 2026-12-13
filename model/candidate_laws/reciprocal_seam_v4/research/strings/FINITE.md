# Finite preparations below the separated price

**Nine ordered tags in 96 launch sites give a finite comparison below the price of every wholly separated channel with the same translation reading.** Three tags work on 34 sites. The price is the dimensionless sum of exchange signs on the [alternating path](../tie_price/README.md). The counts below include the two sites outside each end that the comparison can reach.

[Integer calculation](finite.py) · [Independent sums](test_finite.py) · [Analytic profile](README.md) · [Separation theorem](../tie_price/BOUND.md) · [Ordered tag and funding conditions](../tie_code/README.md)

## What the holders compare

Index the S launch sites from 0 through S−1. Keep vacancies outside. On matched copies just before an even visit, compare the odd sign frequencies of each triple starting at −2 through S−1. Orient even triples left to right, odd triples right to left. For each triple add the first pair's odd probability to twice the last pair's odd probability after a coherent half visit on the first pair. Sum over triples to obtain Q. This takes 36 or 98 triples, two settings each. A sharp configuration on the same seats is a control. Each triple containing both loads then contributes one. A contiguous block of three or nine has Q = 4.

In separate interference comparisons measure z, the real overlap with a copy translated right by two sites. The probability difference between the two output signs gives z when the apparatus erases all route marks. Compare translations by −2 and +2 to get the additional four-site overlap z₄. No location measurement is made first. All attempts count.

| Tags | Sites with exterior | Launch configurations | Q | z | z₄ | Separated floor above | Margin above |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 38 | 5,984 | 1.344516282 | −.979444531 | .924421291 | 1.35004660 | .005530 |
| 9 | 100 | 1,296,543,270,880 | .446393761 | −.996077931 | .984786278 | .44695987 | .000566 |

The final two columns round down. Absolute error at most .0001 in **each complete mean** Q and z still separates both central predictions from the bound. No finite-sample accuracy is presumed. The extra z₄ reading checks the preparation independently.

For cell angle K write y = 1−|cos(K/2)|. The [separated-channel bound](../tie_price/BOUND.md) for N tags is

    f(y) = 8y / [N + √(N²−2(N−1)y)]
         = 4[N−√(N²−2(N−1)y)]/(N−1).

It is increasing and convex. The mean of |cos(K/2)| is at most √((1+z)/2) by Cauchy. Jensen therefore requires any entirely separated ensemble to obey

    Q ≥ f(1−√((1+z)/2)).

Both Q and z are conserved at complete periods on the infinite alternating path. A finite endpoint needs its own analysis once the support reaches it. A mean below the bound excludes complete conversion into independent separated fragments under these conditions. Part of the preparation could still separate. This test gives neither a sharp price for every event nor an absolute work or mass scale.

## Specified finite amplitudes

Take the [mode](README.md) at K = π with t = (1+√(N²+1))/2 and H = −N/2 + it. In the product below j counts occupied sites strictly to the left of site x. Multiply one factor per site.

| Position | Vacant | Occupied |
|---|---|---|
| Even | (H+j−i)/(H+N−i) | w |
| Odd | (H+j)/(H+N) | w (H+N−i)/(H+N) |

With w = 1 the successive vacancies supply the alternating gap factors, including the phase before the first occupied site. Trailing vacancies contribute one. To suppress boundary effects use

    w = sin(π(x−j+1)/(S−N+2))^p
    p = 1/2 for j = 0 or N−1, and 1/8 otherwise.

Only j ≤ x ≤ S−N+j can host the next tag. These exponents and widths were chosen after exploring finite tapers. They specify an engineered preparation. Round each site's real and imaginary coefficients after multiplying by 2²⁰ to obtain Gaussian integers. Multiply the rounded factors and normalize over all configurations with exactly N tags. This recipe **defines** the finite test. The inequalities use its actual coefficients, with no extrapolation from an infinite mode.

The calculation keeps squared prefix and suffix sums at each occupied count. Grouping amplitudes by the exterior of a triple leaves three possible locations for the minority load. If their amplitudes in reading order are a,b,c, four times the unnormalized contribution is

    2|a−b|² + |(1+i)a+(1−i)b−2c|².

The first term reads the original difference. The second includes the half visit. Missing positions outside the launch window have zero amplitude, while empty exterior sites have factor one. This includes every crossing term. Multiplying by the prefix and suffix sums and adding over counts is exactly the full sum. For a translation, pair each site coefficient with the conjugate on the shifted window and require every unmatched site to be empty. Both calculations take a number of operations proportional to NS. The remaining square roots in the threshold are bounded upwards by integer square root with one additional unit of 10⁻¹². The tests also enumerate every three-tag configuration directly and check a shorter nine-tag case by the local permutation formulas.

The supplied comparison directly applies to neutral singles on the ideal path. A charged version needs sufficient funds on **every** active link, coherent flux, reserve and balancing reference in each measurement, and the same alternating tie service. The [ten-seat camera test](../tie_code/README.md) alone cannot supply this window. These are calculated readings for a fresh preparation. There is no inference of self-assembly or archived particle binding.

    m=model.candidate_laws.reciprocal_seam_v4.research.strings
    .venv/bin/python -B -W error -m "$m.finite"
    .venv/bin/python -B -W error -m pytest -p no:cacheprovider -q -o consider_namespace_packages=true --pyargs "$m.test_finite"
