# Did the neighbours miss a whole turn?

**Two settings already identify the short rotation within a wide finite range.** On the [staged charge experiment](intrinsic.md), allow up to 1,200 radians of exchange per continuing count. At ±.0001 absolute error on each probability, the only compatible interval lies inside .78528 to .78552 radians. A much longer rotation can imitate even the third setting outside that search range. An existing reversed-field control distinguishes this particular imitation.

[Measurements](intrinsic.json) · [Interval search](turns.py) · [Results](turns.json) · [Independent two-port calculation](turns_test.py) · [Unknown zero point](offset.md)

## What does B measure?

Use the same source A, H, B at offsets 1442341204, 1442341236, 1442341207. The staged release isolates A–B and keeps H vacant. At each applied field setting f, B compares two negative-charge probabilities after one count. Call them p from the sharp launch and q from the unmarked strict opening. Both are terminal probabilities on separate copies. Use a symmetric two-word exchange with positive strength g common to all settings, a real diagonal gap D that can change, and the same coherent relative sign at preparation. These conditions select the class being tested. They leave the amount of rotation open.

Let r = (q − 1/2)/p, k = √(1 + r²). The [two-word rotation](intrinsic.md#a-charge-only-calibration) gives r = D/(2g), up to a common reversal of the opening sign, and p = sin²(gk)/k². Write a = asin(k√p). Each setting on its own admits infinitely many gains

    g = (jπ + a)/k    or    ((j + 1)π − a)/k,    j = 0, 1, 2, …

## With bounded errors

Enclose the four recorded probabilities for f = −1 and 0 independently within ±.0001. The search uses interval arithmetic throughout and stops at the first j whose lower branch is wholly beyond 1,200. The two lists contain 764 and 766 intervals including the upper companion of the last pair. The only intersection comes from both first branches. The separate test expands their floating endpoints by another 10⁻⁹ and compares every pair. Thus the short rotation assumed in the [offset prediction](offset.md) follows on this domain even if the two settings have completely unrelated gaps. The bound of 1,200 is an explicit search limit. It exceeds 1,500 times the registered gain.

Why keep that qualification? Try a rival two-word generator with g = 1254.0870338541042 and affine r passing through r(−1) = .017588060348529746 and r(0) = .053051124165659075. It was selected after seeing the readings to test identifiability. Substitution and independent matrix exponentiation give the following probabilities.

| Setting | Registered sharp p | Rival sharp p | Registered coherent q | Rival coherent q |
|---|---:|---:|---:|---:|
| −1 | .49996645 | .49996681 | .50884135 | .50879345 |
| 0 | .49969808 | .49969808 | .52650981 | .52650955 |
| +1 | .49916168 | .49915988 | .54413558 | .54418273 |
| −2 | .49996645 | .50633922 | .49115865 | .49094918 |
| −3 | .49969808 | .48062585 | .47349019 | .47436435 |

All six differences on the first three settings are below .00005. The −2 sharp reading alone gives a difference above .006. Use the already computed mirror trials, with the same A–B staging and the adjusted A–H reference. This extra reference contributes a common phase on the isolated words. This control excludes the displayed constant-gain, affine-gap rival. No finite accuracy reading here rules out all arbitrarily fast rotations.

## With exact probabilities

With exact registered probabilities at −1, 0, +1 there is a stronger conclusion. Suppose a second common positive gain G gives the same readings. The measured k values are unchanged. For each field,

    G = s g + m π/k,    s ∈ {−1, +1},    m an integer.

Two signs must agree. At the registered values g = π/4 and r = (2f+3)/(18π), the ratio of any two distinct k values is irrational. Otherwise its square would make π² rational since the three squared numerators 1, 9 and 25 are distinct. The equal-sign equations therefore require both integers to vanish. Positivity forces G = g. This is an identifiability result using the third setting, distinct from forecasting it with the first two.

For completeness, suppose π² = a/b for positive integers. Set F(x) = bⁿ xⁿ(π−x)ⁿ/n!. All even derivatives at zero are integers. Nonzero terms have order n+j even, coefficient proportional to bⁿ πⁿ⁻ʲ and factorial factor (n+j)!/n!, so every denominator cancels. Symmetry gives the same at π. Integrating F(x) sin x from 0 to π by parts repeatedly gives an integer from those derivatives. But the integral is positive and bounded by 2(a/4)ⁿ/n!, which tends to zero. This contradiction proves the claim.

There is a reason arbitrarily fast alternatives return for any finite list of settings. Divide the unit cube with one coordinate per k into N intervals on each axis. Among one more fractional-part vectors of the multiples 0, 1, … of the k vector than there are boxes, two share a box. Their index difference n makes every nk within 1/N of an integer. These differences are unbounded as N increases, or a fixed difference gives exact recurrence and all its multiples work. Taking G = g + nπ and scaling every D by G/g preserves r and its affinity. The sine squared readings then approach their original values arbitrarily closely.

The gain is the product of the exchange rate and the matched duration, a dimensionless angle for a named local exposure. A clock conversion to seconds, an absolute energy offset and an independently calibrated probe scale for [row 23](../row_23/README.md) still require separate measurements.
