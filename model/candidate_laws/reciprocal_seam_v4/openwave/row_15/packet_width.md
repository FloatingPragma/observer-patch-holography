# Can one sharp sweep energy describe a released packet?

**Every input of the four tested families needs a spread of sweep phases.** Even with arbitrary choices of integer turns, any generator of the measured sweep has support wider than .245 radians per sweep on each of these preparations. Reproducing both readings with the specified instrument needs at least twelve dimensions for each family of six. Neither bound locates a rest energy.

[Integer check](test_packet_width.py) · [One comparison](../row_13/whole_release.md) · [Repeated comparison](../row_13/double_port.md) · [High-cost control](clock_alias.md)

## What the holders compare

Use the same simulated twelve-holder releases, fixed exterior, writes and four continuing records per sweep as in the linked experiments. The six input columns V in each family are orthonormal and have uniform neutral order. On fresh attempts record one minus, or record two successive minuses on the same output, counting all releases. On this sector the calibrated bypass with phase 1.82 gives

    Q = (2I − Z − Z†)/4,     Z = exp(1.82 i) U,
    X = V†QV,               Y = V†Q²V.

U is the full sweep. The two measurements use the same normal minus operator (I − Z)/2. The uniform-order check succeeds with certainty on this domain. Its alternative scoring outside the domain cannot enter this inference. Free visits carry both effects to the next calendar origin by conjugation.

The [first receipt](../row_13/whole_release.json) gives plus rates for A, B and C. For H use the [control real rates](clock_alias.json). Take complements and compare with the [joint rates](../row_13/double_port.json). The 36 probes in each case certify the matrix inequality

    Y > c X + (1 − c) X².

| Preparation | c | Strict lower bound on support width in radians per sweep |
|---|---:|---:|
| A, initial low preparation | .190 | .902 |
| B, three extra passes | .020 | .283 |
| C, four extra passes | .015 | .245 |
| H, delayed high-cost control | .060 | .494 |

In particular the bound for C applies to either ensemble retained in the [early charge experiment](../row_14/charge_anchor.md). The bounds need no independent identification of the two charge labels.

## Why a six-dimensional closed description fails

Since 0 ≤ X ≤ I, the inequality gives Y − X² strictly positive. This difference is the Gram matrix of (I − VV†) QV. All six columns have independent components outside the preparation space. Thus the combined columns V and QV have rank twelve. Any closed finite unitary model with this effect and the same coherent input and repeat rules must accommodate them. Forcing closure on the six inputs alone gives Y = X² and fails the check. The extra directions need not be different species, fragments or twelve distinct spectral lines. The result assumes the supplied coherent receiver. An arbitrary device with memory could record different joint frequencies.

## Why integer turns cannot remove the width

For any self-adjoint J with U = exp(−iJ), the measured Q is q(J) with q(E) = sin²((E − 1.82)/2). On any input or mixture write x and y for the two frequencies. Since the mean of X² is at least x², the measured variance v = y − x² exceeds c x(1 − x). In particular 0 < x < 1.

Let m and M bound the support of q on this input, and δ = asin√M − asin√m. Averaging (M − q)(q − m) ≥ 0 and using

    x(1 − x) sin²δ − (M − x)(x − m) = (x cosδ − √(mM))²

gives v ≤ x(1 − x) sin²δ. Thus δ > asin√c. The function asin√q(E) is half the distance from E to 1.82 + 2πℤ. Its slope in magnitude is at most one half. The support of J on that input therefore has width greater than 2 asin√c for every lift of the phases.

This constrains spectral support, even if the outermost lines carry very little weight. It does not measure a decay width, identify J with the summed visit costs, or decide whether a localized packet contains a stable component. A conserved observable with no specified relation to U need not obey this bound.

## Finite sensitivity

Allow absolute error 10⁻⁶ in each binary frequency including calibration. In the six-dimensional Hermitian reconstruction the diagonal error is at most one such unit and each off-diagonal real or imaginary error is at most two. A row sum bounds each operator error by 16 units. The test checks that the measured X plus its allowance has norm below .03, using positivity of the true effect for the lower side. In Y − cX − (1 − c)X² the error is at most 16[1 + c + .06(1 − c)] units, below 20. The script subtracts 20 units before checking positive definiteness with exact integer pivots. The tabulated roundings use an upper bound on sine through the fifth power.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_15/test_packet_width.py
~~~
