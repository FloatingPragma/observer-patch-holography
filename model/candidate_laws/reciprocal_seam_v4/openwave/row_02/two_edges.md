# What can one contact tell us about both edges of the dispersion?

**Two prepared charge currents predict a third and recover both edge inertias.** For the [staggered guide](STAGGERED.md) the nearer inertia agrees with a separate sharp-return calibration. Dividing either the half-gap or its half-angle sine energy by the coefficient of squared momentum gives a different answer. These comparisons leave the absolute rest energy open.

[Probabilities](two_edges.json) · [Launches and decoder](two_edges.py) · [Independent contact check](test_two_edges.py)

## What the two holders read

Use the [same 25 holders, electric writes and exterior](STAGGERED.md#who-reports-what), Level 1, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. These are simulated follow-ups. Prepare the one lower coherently on **43 and 40**, positions 11 and 12. On fresh copies compare the probability that 40 has the lower at release and one continuing count later. The increase J is the signed transfer across their bond. The first native matching visits that bond. Every other active pair has two vacancies.

A complete native sweep takes six continuing counts including waits. The [interior transfer rule](STAGGERED.md#from-sharp-returns-to-the-transfer-rule) has a representation by two alternating rotations per sweep. We prepare just the incoming amplitudes for one bond of that representation. The identity below relates its current per cell to J. **No packet speed over six native counts was measured.** Reordering contacts for a sharp return does not preserve arbitrary packet positions.

## Two curvatures determine every branch velocity

Use one cell of two sites. With p the crossing probability, β the calibrated alternation angle and k the cell phase measured from the nearest approach, write

    a = (1−p) cos β,        cos ω = a + p cos k,
    δ = acos(a+p),          γ = acos(a−p).
    m₀ = sin δ / p,         mπ = sin γ / p.

For open gaps these are the magnitudes of the inverse curvatures at k = 0, π. The branch with multiplier exp(−iω) has velocity v = p sin k / sin ω in cells per sweep. Its partner reverses the sign. For 0 < k < π define t = sin²(k/2). Then

    Y(k) = sin²k (1/v² − 1) = (1−t) m₀² + t mπ².

Indeed cos ω interpolates linearly between cos δ and cos γ. Interpolating their squares and then subtracting the square of the interpolation leaves 4p²t(1−t). This proves the identity. Dividing through by 4t(1−t) gives the speed supremum 1/√(1+(m₀+mπ)²/4), attained for t = m₀/(m₀+mπ) or in the corresponding endpoint limit.

The [compensated uniform guide](GUIDE.md#which-mass-does-this-measure) has β = 0. The near gap closes and m₀ vanishes as a limit. The far edge gives 2√((1−p)/p), the uniform-guide inertia. This recovers the [single-edge sine relation](../rest_reference/shell.md#what-relation-does-the-registered-exchange-obey) after shifting the momentum origin to that edge. The two nonzero edge terms are needed on the staggered guide.

## Which preparation realizes v?

Use A, B(K) and D = diag(exp(iβ), exp(−iβ)) from the [two rotations](STAGGERED.md#from-sharp-returns-to-the-transfer-rule), K = k+β+π. Take a unit eigenvector u of D B(K) A with multiplier exp(−iω). Write (e,o) = A u. The intercell bond receives

    b = (o, exp(iK)e),        R = [[√(1−p), i√p], [i√p, √(1−p)]].

The total incoming weight is one. In the ordered pair (odd, next even) let P select the second entry. Changing basis from the cell to this bond multiplies its second entry by exp(iK). Differentiating the eigenvalue equation gives i times the expectation of U†∂ₖU for U = D B(K) A. Differentiating the input and output basis factors of B contributes −P and R†PR respectively. Thus

    v = b†(R†PR − P)b.

On the native odd bond the diagonal prices left and right are (−3−f)²/108 and f²/108 up to a common term. With θ from the [contact factorization](GUIDE.md#why-the-recorded-priorities-allow-this-comparison), this contact is H R H up to scalar, H = diag(exp(−iθ/2), exp(iθ/2)). Supply H†b at release, with each lower location carrying its corresponding fields. The output H leaves the charge probabilities unchanged, proving J = v for this comparison. The opposite eigenvector gives −v.

The **source** uses the registered rates and the specified background to prepare the spinor. The **decoder** uses just the two currents and their programmed k. The test of the third current is held out from the inversion. It is conditional on this mode preparation and its phase convention. The full tree is evolved for the measured count with the native schedule.

## Predictions and a control

| f | J at π/3 | J at 2π/3 | Predicted at π/2 | Measured at π/2 |
|---:|---:|---:|---:|---:|
| −1 | .652326 | .446944 | .57653245–.57653288 | .57653267 |
| 0 | .634836 | .444885 | .57025078–.57025121 | .57025099 |

Call the first two Y values l and h. Then m₀² = (3l−h)/2, mπ² = (3h−l)/2 and the positive third current is 1/√(1+(l+h)/2). If a copy of the incoming side is retained, even **refitting** on the first two marked currents misses the third by over .013 in both backgrounds. The code realizes this control by a fair random sign on the left input. In particular, reversing the relative sign at k = π/2 preserves the two initial site probabilities. It changes J to twice the marked final probability minus the original final and initial probabilities, giving .052313 and .153366 instead of .576533 and .570251. The momentum and the mode phase are programmed. The terminal transfer alone cannot identify them.

| f | m₀ from currents | mπ from currents | m₀ from sharp returns | δ/p | 2 sin(δ/2)/p |
|---:|---:|---:|---:|---:|---:|
| −1 | .128473–.128500 | 2.000128–2.000132 | .128477–.128498 | .128565–.128586 | .128543–.128564 |
| 0 | .383100–.383110 | 2.000886–2.000890 | .383101–.383109 | .385480–.385488 | .384885–.384893 |

The last three columns use [40's sharp returns](staggered.json) alone. The proposed conversion p is motivated by the exact identity

    E² = 4 sin²(δ/2) + p P²,        E = 2 sin(ω/2),   P = 2 sin(k/2).

Its derivative dE/dP = v cos(ω/2)/cos(k/2) would predict .70563 and .69416 at the middle setting if used directly as the charge current. Both miss by over .12. Thus this change of variables preserves a square-root formula but changes the derivative relevant to the measured current. Other independently calibrated rulers require their own test. Adding a common price per lower leaves all these rates unchanged.

## Precision and replay

Each triple of probabilities in the receipt gives 40's initial, final and marked final rates. Allow absolute error 10⁻⁷ per probability including preparation, analysis and numerical discrepancies at the programmed k. This is a resolution target on ideal simulated probabilities. The current error is at most twice that. Evaluate Y at both ends of the positive current interval, propagate the linear combinations with adverse endpoints and take the positive roots. The sharp columns separately use the [count intervals](STAGGERED.md#uncertainty-and-controls). Neither the field setting nor a rest anchor is inferred from this current comparison.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_02
.venv/bin/python -B -W error -m "$p.two_edges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_two_edges"
~~~
