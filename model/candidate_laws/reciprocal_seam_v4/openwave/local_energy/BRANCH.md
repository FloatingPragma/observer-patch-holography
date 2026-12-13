# Can two bridge experiments replace the calibrated phase kick?

**Yes for the exact registered predictions, and on a stated range at finite precision.** At 16 and 12 make two preparations and take three probabilities, using only the [previous transfer and sign comparisons](../../research/common_source/price.py). Together they determine g and χ within the positive two-coefficient generator family without selecting the shortest phase by hand. A single preparation can leave an unlimited number of possible phase turns.

[Calculation](branch.py) · [Probabilities and intervals](branch.json) · [High-precision check](test_branch.py) · [Independent field calibration](SCALE.md)

## What to read

Use the same fixed exterior convention as in the [contact price test](../../research/contact_price/README.md). Set the initial link reading to zero in each prepared sector. Align one continuing record from each release. Detect transfer of a distinguishable colour across 16–12. Compare the exchange sign on separate copies of the second preparation, including the corresponding electric write.

| Initially at 16 and 12 | Measurement at one count | Registered probability |
|---|---|---:|
| Colours 1 and 2 | Transfer | .500000000 |
| Vacancy and colour 1 | Transfer p | .499996272 |
| Vacancy and colour 1 | Odd sign o | .497052708 |

The two readouts on the second preparation give a = χ/(2g) = (1−2o)/(2p) by conservation of the isolated two-word generator. Its transfer also gives sin²(w) = p(1+a²) where w = g√(1+a²). The equal-charge transfer gives sin²(g). The initial preparations, link units, full exchange and common coefficient across sectors are assumed. No attempt is made to prepare a coherent superposition across the two exterior sectors.

## Exact identification on this law

Let g₀ = π/4, χ₀ = 1/108 and w₀² = g₀² + (χ₀/2)². A positive rival reproducing the exact equal-charge result has g = k g₀ for some positive odd integer k. The ratio a fixes χ = k χ₀ and hence w = k w₀. Equality of the detuned transfer requires (k±1) w₀ to be an integer multiple of π for at least one sign. But w₀/π is irrational since its square is 1/16 + 1/(216π)². Thus k = 1.

For completeness, suppose π² = A/B with positive integers A and B. Set f(x) = Bⁿ xⁿ(π−x)ⁿ/n!. Every even derivative at zero is an integer. Expand the polynomial and observe that each surviving derivative order m lies between n and 2n, so m!/n! is integral and the remaining exponent 2n−m of π is even. The same holds at π by symmetry. Repeated integration by parts makes ∫₀^π f(x) sin(x) dx an integer. Yet it is positive and bounded by 2(A/4)ⁿ/n!, which tends to zero. This proves the irrationality used above.

This argument establishes uniqueness for the exact model outputs. Rounded observations require an error analysis.

## Finite resolution

Assume a rival must match each of the three nominal probabilities to within .000001. Use the displayed centres, padding the two rounded entries by a further .000000001. The [rational interval calculation](branch.py) gives

    .000017 < √(1+a²) − 1 < .000018,
    |p(1+a²) − 1/2| < .000016.

The first reading places g within .000001001 radians of an odd multiple of π/4. Indeed the magnitude of the probability shift at distance δ from the nearest such centre is sin(2δ)/2 on 0 ≤ δ ≤ π/4. At .000001001 it already exceeds .000001 by the cubic lower bound on sine.

Consider 0 < g ≤ 1000π, a sensitivity range chosen for this check. For any centre from 3π/4 onward, w lies between .000038 and .057 radians above that centre, allowing even .000002 radians of error in g around it. Thus |sin²(w) − 1/2| exceeds .99 × .000038, contradicting the second bound. On the remaining branch,

    .78539716 < g < .78539917,      .00925608 < χ < .00926244.

The range is essential. For instance k = 34996501 keeps the first probability exact and passes the other two within .000001. The [60-digit calculation](test_branch.py) checks this alias. Over unbounded rates arbitrarily good approximations are possible. Among many multiples of 4w₀ modulo π two must approach within one partition cell. Their difference added to w₀ corresponds to a multiplier 1 modulo 4. The [signed field kick](SCALE.md) gives a separate test when its phase is calibrated and the field shares the same coefficient.

## What the calibration buys

Use this inference in place of the shortest-branch assumption for the [bridge clock](GEOMETRY.md), or keep the pulse as a separate test of the common electric price. The two positive rates are identifiable in radians per matched count on this family. The assumed generator, the matching of clocks across trials, the physical origin of the coefficients, the field interpolation between counts and a rest-energy reference remain separate questions. One can still add a constant per stock to all complete preparations with the same inventory. This gives no calibration in seconds, metres or MeV.

[Release, Level 1 manifest and replay](README.md#replay). Use module `branch`. The trials are new calculations on existing wiring.
