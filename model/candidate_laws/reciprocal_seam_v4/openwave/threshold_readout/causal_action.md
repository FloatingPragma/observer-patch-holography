# An action for the eight measured electric responses

**Four measured response matrices distinguish two descriptions.** An action with one auxiliary multiplier per electric reading predicts the weak response on this guide. An action using only the eight readings, with each pulse coupled directly to the corresponding reading, fails a symmetry test even with arbitrary finite memory.

[Pulse records](nine_scale.json) · [Inverse experiment](inverse_field.md) · [Exact checks](test_causal_action.py) · [Action with oscillator coordinates](cut_action.md)

## Which records enter the equation?

Use the [held nine](../row_15/nine_meter.md) on holders 1557806147 through 1557806862, one stationary line at a time, N or P. Level 202 radius 7,904, release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies contacts and priorities. The preparations and calibrated pulse experiments are simulations. Keep the ninth exchange held, its electric wait, zero exterior and parked faces.

At local visit index t on cut i, let Jᵢ(t) be the coefficient of the phase exp(iJF) applied by the neighbouring holders. Let yᵢ(t) be the first-order change in their mean flux F in thirds, measured on fresh copies. Each cut has appointments on only one parity, t+i odd. Set unused components to zero. Two index units on a cut span one sweep of four continuing counts. The [clock construction](reciprocal_clock.md) aligns the contacts without assigning elapsed physical time.

The ordered source comparison −2 Im ⟨Fᵢ(later) Fⱼ(earlier)⟩ gives the pulse slope. Collect slopes at aligned lag n+2 in Bₙ. The first possible lag is |i−j|+2. B₀ is positive diagonal on both launches. Write V for the convolution inverse of B, keeping the two-index shift explicit.

    y(t+2) = Σₙ≥₀ Bₙ J(t−n)
    J(t)   = Σₙ≥₀ Vₙ y(t+2−n)
    V₀ = B₀⁻¹,     Vₙ = −V₀ Σₖ₌₁…ₙ Bₖ Vₙ₋ₖ.

On any finite window starting at 0 with no preceding drive, a quadratic action is

    S = Σₜ₌₀…T λ(t)ᵀ [ Σₙ₌₀…t Vₙ y(t+2−n) − J(t) ].

Vary λ to obtain the second equation. Vary y(2) through y(T+2) to obtain the transposed equation, which sets λ to zero by backward substitution. The forward equation has the unique retarded solution by the invertible diagonal block. Only |i−j| ≤ n contributes to Vₙ by induction. This gives a finite neighbourhood at each delay, with memory through the window. The multipliers are mathematical variables. The [measurements](nine_scale.md) supply the coefficients through n = 9, sufficient for T ≤ 9. Longer histories need further coefficients from the source or measurements. The [separate pulse trains](inverse_field.md#predict-one-later-reading-without-observing-the-intermediate-cuts) test the prediction at one output through n = 5.

## Why a direct action on the measured fluxes fails

Suppose a real quadratic action on y alone has finite temporal range in the interior and source term −Σ J(t)ᵀ y(t). Require agreement for every finite pulse train. Its Hessian H must give Hy = J. The retarded relation fixes this inverse even if H is allowed to look ahead a finite number of appointments. Indeed every sequence of readings with a finite start can be produced up to any finite stop by forward substitution for the pulses. Test a row of H with the stop beyond its last argument. Hence

    H(t,u) = Vₜ₊₂₋ᵤ,      Vₙ = 0 for n < 0.

Equality of mixed derivatives requires Vₙ = V₄₋ₙᵀ. For odd t compare the equation at cut 0, index t, with that at cut 3, index t−1. One coefficient is V₃[0,3]. Its required partner V₁[3,0] is exactly zero by the travel bound. The [rational check](test_causal_action.py) gives these upper bounds including calibration error.

| Coefficient | N | P |
|---|---:|---:|
| V₃[0,3] | < −.02482 | < −.02011 |
| V₅[0,3], paired with negative index | < −.04932 | < −.03620 |

An independent check expands V₃[0,3] over paths from cut 3 to cut 0. At index 3 every path is monotone. Writing dᵢ = B₀[i,i] and bᵢⱼ = Bⱼ₋ᵢ[i,j] for i < j gives

    d₀ d₃ V₃[0,3] = −b₀₃ + b₀₁ b₁₃ / d₁ + b₀₂ b₂₃ / d₂ − b₀₁ b₁₂ b₂₃ / (d₁ d₂).

This compares the two **equation** coefficients. A retarded response alone need not be symmetric in time. A control uses V₀ = V₄ = I, V₁ = V₃ = −A/4 for nearest-neighbour adjacency A, and zero otherwise. Its Hessian is symmetric and the retarded signal B₃[0,3] = 1/64 passes through three links. The control passes the inverse symmetry test.

Reversing the labels or changing the origin for each cut consistently in both records permutes both indices of H and preserves the failure. Shifting only the source by one sweep changes the coupling. In the two directions the inverse formula then replaces t+2 by t+c for c = 0 or 4. Symmetry requires Vₙ = V[2c−n]ᵀ. For c = 0 the nonzero third coefficient has no partner. For c = 4 the difference V₀[0,0] − V₈[0,0] exceeds .38 on both lines. More general source filters, extra dynamical coordinates and actions with unbounded temporal range are outside this exclusion. In particular the [four-cut action](cut_action.md) retains auxiliary modes.

For the uncertainty calculation take entrywise error Eₙ = .000025 on each permitted slope, zero on structural zeros, as in the [inverse experiment](inverse_field.md#exact-bounds-including-the-unmeasured-future). With nominal Vₙ and error radius Rₙ start with R₀ = (B₀−E₀)⁻¹ − V₀. For n > 0 sum over k = 1…n, using entrywise absolute values and matrix products.

    W = Σ Bₖ Vₙ₋ₖ
    D = Σ [ |Bₖ| Rₙ₋ₖ + Eₖ (|Vₙ₋ₖ| + Rₙ₋ₖ) ]
    Rₙ = V₀ D + R₀ (|W| + D).

The product inequality bounds each nominal recursion by induction. No later coefficient enters this test.

## How well can one change of interaction fit both locations?

Use the [two four-cut ratios](inverse_field.json) Qₐ from the inverse, at placements a = 0 and 2. Write rₐ = Qₐ(−.04)/Qₐ(+.04) for alternating versus equal signs at the same attenuation per sweep. Separate filters at each source and receiver cancel. A temporal factor depending only on link distance, with arbitrary fixed strengths for each pair, predicts one r for both placements. The recorded bounds include the unmeasured tail.

| Line | Lower bound L on r₀ | Upper bound U on r₂ | Worst absolute miss above | Worst relative miss above |
|---|---:|---:|---:|---:|
| N | 2442809 / 2009029 | 1227981 / 1161375 | .079282 | 6.9751% |
| P | 3147208 / 2593642 | 819474 / 857328 | .128792 | 11.8742% |

For any common prediction p, at least one absolute error is ≥ (L−U)/2. At least one relative error `|p−rₐ|/rₐ` is ≥ (L−U)/(L+U). For the closest allowed endpoints L and U the arithmetic and harmonic means respectively attain these bounds. These are sharp using the two separate intervals alone. Joint calibration constraints could increase the misses.

This is an effective equation for the specified measurements and supplied stationary preparations. The contrast depends on where the observers probe the guide. It supplies no universal coupling change or prediction of its onset from a lightest charged excitation.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_causal_action" "$p.test_inverse_field"
~~~
