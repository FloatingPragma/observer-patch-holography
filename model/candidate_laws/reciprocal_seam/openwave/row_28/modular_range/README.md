# Can one cap tell time and optical distance together?

**Three readings can rule out a proposed point detector without knowing the distance, the absolute signal strength or the clock gain.** On the complete registered Level 3 sphere the pole at `generic_1` returns 1, 0.574778 and 0.175202. The first two allow at most **0.147394** for the third in the ideal model below. All six comparisons there exceed their individual bounds. The clock changes with the preparation. The round conformal control itself misses a point prediction slightly, which matters when interpreting this result.

[Design](DESIGN.md) · [Readings](record.json) · [Instrument](read.py) · [Tests](test_range.py) · [Scalar algebra in Lean](Range.lean)

## What the observers compare

Take one nominal hemisphere at each of the three [Collider landmarks](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/screen.py). At the pole and at ±30° along one meridian, observers combine interior electric seam differences to measure a sideways derivative. The least-norm stencil differentiates a quadratic on twelve nearby faces and cancels any common offset. The replay solves for a representation by actual interior bonds and checks it. The stations within one hemisphere share **one cap's modular time**. They compare three self correlations and all three cross correlations.

Use the [declared ground preparation](../../../SPEC.md#declared-construction) and the cap algebra of electric differences with flux conditioned on its sum. For a linear probe F and reference density σ evolve the probe by the reference modular flow. Compare the real part of tr(√σ Fᵢ(s) √σ Fⱼ). This is also the symmetrized correlation smoothed in real modular time by sech(πs). In the eigenbasis of σ a pair of weights a,b changes from (a+b)/2 to √(ab), a factor sech(log(a/b)/2), the Fourier transform of the smoothing kernel at that frequency. Modes with one weight zero make no contribution. Divide by the geometric mean of the two smoothed self readings at zero.

These are predictions from simulated covariance measurements on repeat preparations. The modular delay is dimensionless. It does not time a free signal between different caps or calibrate physical proper time. The [OPH paper](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L3762-L3791) states separate support and normalization hypotheses for a geometric flow. The [cap-size proposal](../../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L2927-L2950) concerns varying cap shares. Here the observer's aperture stays fixed and the two probes move within it.

### Two reconstructions

For the Gaussian comparison the real symmetrized covariance of each normal mode oscillates as cos(εs). In the [principal-angle reduction](https://github.com/muellerberndt/large-defect-collider/blob/a8956f09caa3c7cb2e6d4749a9d2a7e202171e27/science/sphere_vacuum/caps.py#L86-L169) its smoothing factor is sin θ = sech(ε/2). If bᵢ contains the rotated electric weights at station i, then

    Cᵢⱼ(s) = ½ Σₖ bₖᵢ bₖⱼ sin θₖ cos(εₖs).

Discard the unresolved sines below the reader floor f. The absolute omitted numerator is at most f ‖bᵢ‖ ‖bⱼ‖ / 2. With e the largest such self bound divided by its retained self reading at zero, the normalized error is at most 2e/(1−e) by Cauchy–Schwarz. It is below 4 × 10⁻⁷ in every case, conditional on the calculated decomposition.

For a numerical check independent of the principal-angle calculation, let A and B be the conditional electric and flux factors, with 2X = AAᵀ, 2P = BBᵀ and ABᵀ = I. Factor X = LLᵀ and form R = [BᵀL − ½(L⁻¹A)ᵀ]/√2. We verify RᵀR + I/4 = LᵀPL. A singular value t of R gives a smoothing factor t/√(t² + 1/4). This avoids subtracting nearly equal numbers for modes close to purity. The two computations agree within 0.0001. This numerical check supplies no physical error bound.

## Prediction and inversion

For the continuum control take the [conformal map from the Einstein cylinder to hyperbolic space](https://arxiv.org/pdf/1102.0440#page=14), specialized to a hemisphere. For unit sky direction n let h = n·pole > 0. In the null lift (1,0,n) with two negative axes, a boost of the second time axis and the pole by 2πs replaces the negative inner product of two lifts by 1−nᵢ·nⱼ+hᵢhⱼ(1−cosh(2πs)). The half-period shift s → s+i/2 changes the minus to plus. A conformal scalar two-point function of dimension Δ therefore gives, up to a common scale,

    Kᵢⱼ(s) = [hᵢ hⱼ (cosh d + cosh(2πs))]^(−Δ),
    cosh d = 1 + (1−nᵢ·nⱼ)/(hᵢ hⱼ).

At points on the meridian, first derivatives sideways vanish and the mixed derivative of the bracket is −1. The normalized mixed derivative is

    P(s) = [2/(cosh d + cosh(2πs))]^p,       p = Δ+1.

The free conformal scalar on the two-dimensional sky gives p = 3/2. A free conformal scalar with one more spatial dimension gives p = 2. The latter is a comparison field restricted to that plane. An exponent alone cannot identify a spacetime dimension.

Take u = acosh(2)/(2π). With the stated calibration P^(−1/p) increases by 1/2 and 3 at u and 2u. A common unknown gain gives increments F and 4F(1+F), independent of separation. The receipt fixes F from the pole's first two readings and predicts the third at all pairs. It also compares the zero-delay distances with additivity along the meridian. Under a separate identification with a central static vacuum meridian, cosh d = 1/q for a stationary clock ratio q, and S/B = 1−q² for shell and horizon areas S and B. This would give q = cos(30°) and S/B = 1/4. The registered zero-delay pole pairs instead infer q from 0.841848 through 0.933184 under that interpretation.

**Stronger check after inspecting the first replay.** Even allowing each pair its own constant gain, put x,y,z equal to the positive responses at 0,u,2u. For a = (x/y)^(1/p) and b = (x/z)^(1/p), the double angle identity gives

    b − (2a−1)² = 2(cosh d−1)(a−1)² ≥ 0.
    z ≤ x [2(x/y)^(1/p)−1]^(−2p).

For x ≥ y the ceiling is largest at p = 3/2 among all p ≥ 3/2. Indeed log(2 exp(t)−1) is concave on t ≥ 0 and vanishes at zero, so its ratio to t decreases. Apply this at t = log(x/y)/p. The smallest excess across the six `generic_1` comparisons stays above 0.007 even if x,y,z each move by 0.0001 against the result.

## How much can the detector itself change?

| Pole preparation | First delay | Second delay | Point ceiling | Same finite stencil on continuum at second delay |
|---|---:|---:|---:|---:|
| Registered generic 1 | 0.574778 | 0.175202 | 0.147394 | 0.128863 |
| All offers generic 1 | 0.570210 | 0.165343 | 0.143848 | 0.128422 |
| Round conformal generic | 0.546693 | 0.127230 | 0.126636 | 0.128399 |
| Same round mesh without curvature coupling | 0.572142 | 0.150718 | 0.145340 | 0.128399 |

The last column applies the actual signed weights to K at p = 3/2. Changing the mass term on the round mesh also changes the treatment of the constant mode. At both round conformal poles the point error is below 0.0006. At other locations on that same mesh finite errors can exceed 0.01. Signed aperture averaging need not preserve the point inequality. All registered readings together differ from the finite continuum calculation by RMS 0.03747 at p = 3/2 and 0.10497 at p = 2. This favors the former of these two probe models but establishes neither a geometric clock nor a radial null signal. The comparison rejects the exact point reading on this instrument. A different observable or a controlled refinement remains possible.

## Reproduce

Release `20261203-electric-seams-v1`, Level 3 observation manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The mounted archive agrees with the repository copy. With the Collider checkout beside RER, from RER run

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/modular_range
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.modular_range.read
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$d/Range.lean")
~~~

Append `--mounted` to the reader to verify the original data. The design fixes the three delays and twelve-face stencils. Final replay resolves equal sky distances by index after rounding dot products to eleven decimal places. This is a retrospective model comparison.
