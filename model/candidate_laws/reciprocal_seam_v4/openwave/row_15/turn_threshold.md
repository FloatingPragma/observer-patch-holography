# What would a low conserved cost require on the signed ten?

**One whole turn of price range is insufficient.** For the sweep action obtained by continuously increasing all four visit durations together, beating a [feasible independent pair](fragment_flow.md) requires a spread above **8.104 radians per sweep** in the uniform neutral sector. For column 6 of preparation C, more than **77.5%** of its weight would have to lie on the lowest turn. Its measured phase, folded into a single interval, already gives a tight mean between **2.0605 and 2.0830**.

[Integer checks](test_turn_threshold.py) · [Single sweep](clock_alias.md) · [Two minus outcomes](../row_13/double_port.md) · [Uniform reference](residual.md) · [Independent pair](fragment_flow.md)

## What the holders can actually measure

Use [the signed ten and two vacancies](../row_13/escape.md) between 1557806156 and 1557806862. These are simulated follow-ups on Level 202, radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`. Hold the exterior at zero, park the faces, keep all electric writes and allow four continuing counts per sweep. Compare angular prices on these same counts. Use the [isolated reference](fragment_flow.md) with only the middle exchange suppressed. Its 3.473363 is an attainable independent price on this convention. The visit cost and the best fit to shorter delays give different prices on the same pair.

Start with [C](../row_13/filtered_split.md) or the [high visit cost control H](clock_alias.md) with uniform neutral order K = 1. On separate attempts use a calibrated bypass with α = 1.82. Measure the plus rates p and r for the real and imaginary parts of exp(iα) U, and the joint rate y of two minus results on the same output. Count all releases. U is the joined sweep. For any generator J with U = exp(−iJ), let δ be J−α reduced to [−π,π), and u = |sin(δ/2)|. Functional calculus gives

    x = 1 − p = mean u²,      y = mean u⁴,      1 − 2r = mean sin δ.
    |mean(α + δ) − (α + 1 − 2r)| ≤ π √(xy).

Indeed 2 asin u − 2u√(1−u²) starts at zero with derivative 4u²/√(1−u²). Dividing its integral by u³ gives an increasing function bounded by its endpoint π. Thus |δ−sin δ| ≤ πu³, and Cauchy gives the result. The bounds also cover an atom at the endpoint. This comparison measures a **folded mean**, which generally differs from the angle of a mean return.

## How much can a whole turn change?

For nonnegative J write J = α + δ + 2πN. As α < π, the integer N is nonnegative, and N = 0 precisely when J < α + π. Hence for a lower bound L on the folded mean,

    mean J < 3.474  implies  probability(J < α + π) > 1 − (3.474 − L)/(2π).

| Preparation | Upper x | Upper y | Upper r | Lower L | Required weight |
|---|---:|---:|---:|---:|---:|
| Every mixture or superposition in C | .0193 | .000801 | .6203 | 1.567 | .696 |
| Every mixture or superposition in H | .0176 | .001600 | .5183 | 1.766 | .728 |
| C column 6 | .018303 | .000695 | .374126 | 2.0605 | .775 |

All bounds include 10⁻⁶ absolute error per binary rate. The [integer reconstruction](test_packet_width.py) allows 16 such units per matrix from the 36 probes. Column 6 uses its three frequencies directly. The same comparisons survive the [8,000-count flight](../row_13/late_cost.md) despite its rising visit cost. Adding 2π to every line leaves all three observed frequencies fixed. These tests therefore constrain an assignment of turns without determining it.

## What does the source action require?

For the remainder use the additional [continuous calibration](fragment_flow.md#the-extra-premise). On K = 1 take the product U(d) of the four visit exponentials with durations multiplied by d from 0 to 1. Take a continuous Hermitian logarithm J(d) starting at zero in this space. This interpolation belongs to the calculation. The observers run the registered visits.

Every visit generator is positive semidefinite. The instantaneous phase slopes are nonnegative because i U†U′ is a sum of unitary conjugates of those generators. On a simple ray its expectation is the phase slope. At a multiple phase the first-order slopes are eigenvalues of its compression, as follows by projecting the differentiated eigenvalue equation. Locally one can place a logarithm cut in a gap and diagonalize the analytic Hermitian family on the real parameter interval. The continued prices therefore stay nonnegative even through coincidences.

Write τ for normalized trace in this 69,300-dimensional space. The determinant fixes τJ(d) = d τΣHⱼ, since the difference of the unnormalized traces starts at zero and remains a multiple of 2π. The [sector calculation](residual.md) gives

    μ = τJ(1) = 52/27 + (π/4)(31/3) = 10.0417069…
    |τU(1)| < .018.

The trace of the return is also a bypass comparison averaged over a uniform complete basis, with the same phase convention. Here the bound uses the [independently checked trace](test_residual.py), with over .0008 margin. Let b be the largest price in this sector. For t ≥ 0,

    t ≥ (π/2)(1 − cos t) − sin t.

The difference vanishes at 0 and π. Its derivative is 2 cos(t/2)[cos(t/2) − (π/2)sin(t/2)]. It first increases then decreases to zero on [0,π], and increases from π to 2π. Each further turn adds 2π. Apply the inequality to t = b − J and average. Then

    b ≥ μ + π/2 − √(1 + π²/4) |τU| > 11.578.

A mean below 3.474 requires the minimum to fall below that value. The full range must then exceed 8.104. If all prices remained within a single turn the minimum would exceed 5.295. To reach the wider range there must be an intermediate d at which two continued prices first differ by 2π while the corresponding sweep phases coincide. This concerns the **whole sector**, distinct from the [support width of one packet](packet_width.md).

A [separate test in the two reflection sectors](turn_mirror.md) strengthens the condition. For the whole C family to beat this comparison, at least 9,192 pairs of continued branches would have to meet a whole turn apart within their own reflection signs, counting multiplicities.

The calculation supplies necessary conditions. We have no proof excluding such a coincidence on the joined twelve-holder release. Even beating one independent control would leave other divisions and the identification of a stable localized body to check. No rest mass follows.

~~~sh
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/row_15/test_turn_threshold.py
~~~
