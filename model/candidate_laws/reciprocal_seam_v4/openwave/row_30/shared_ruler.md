# Can a common clock and ruler make the two curvature tests exact?

**No shared change of additive units can do so.** The two electric preparations on the same five cells require different squared speeds to identify their half-gaps with their inertial rest energies. Both requirements are also distinguishable from the speed of the neutral comparison. This leaves the [approximate matter-wave result](README.md) intact.

[Calculated records](waves.json) · [Interval checks](test_shared_ruler.py) · [Earlier six-holder comparison](../row_02/three_cells.md#a-rest-energy-test-that-can-fail)

## What the holders compare

Keep the [ten holders and matching order](README.md#the-comparison) of Level 4, seed 2026120113, release `20261203-electric-seams-v1`, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`. Use the angular phase per two continuing counts from release and the signed phase gradient per cell relative to the alternating carrier. The clock alignment, cell spacing and short branch are supplied. The sharp crossings and three central returns on fresh releases are simulated probabilities.

For each charged preparation let p be the sharp transfer probability at count one. At zero envelope gradient, write R₂ for the sum of the Z, X and Y returns at count four. Recover the positive half-gap δ from cos²(2δ) = (5R₂−1)/2. The [interior transfer identity](README.md#from-the-ordered-visits-to-the-band-bound) then fixes the curvature

    cos ω = cos δ − p (1−cos k),
    ω′(0) = 0,    ω″(0) = p / sin δ,    m = 1/ω″(0).

Here m is an inverse curvature in cell and sweep units. The inference uses the repeated interior equation. No acceleration was measured on these copies. If ω is the positive energy in phase units and k is the momentum, an exact massive dispersion requires δ = m c². The neutral upper supplies c² independently from its own sharp transfer and gapless stencil.

| Preparation | Required squared speed δp/sin δ | Offset b needed for δ + b = m c² with the neutral speed |
|---|---:|---:|
| f = −1 | [.5000185640, .5000185665] | [−.00000092866, −.00000092843] |
| f = 0 | [.5001671160, .5001671185] | [−.000025067, −.000025065] |

The neutral interval lies inside [.4999999989, .5000000011]. Allow 10⁻⁹ absolute error per raw probability, including the sharp transfers. The factor on the return error is 7.5. On both inferred intervals t/sin t increases and c² sin t / p − t decreases. The check evaluates the endpoints and independently compares the registered source formula. This sensitivity calculation holds the model of the interior and the phase calibration fixed.

## Why the discrepancy survives a change of units

A smooth common calibration additive under concatenation of the same clock and cell intervals is linear. For integer multiples this already follows by repetition. The corresponding frequency and wave number transform by the dual linear map. Independent rescalings ω′ = aω and k′ = bk multiply every squared speed by a²/b², preserving both disagreements.

Even allow a common invertible linear mixing of time and space. Pull back an exact quadratic mass shell to the native axes. Each setting must satisfy

    Aω² + 2Bωk + Ck² = constant for that setting.

Differentiating at k = 0 gives 2Bδ = 0. Thus B vanishes and nondegeneracy requires A ≠ 0. The second derivative gives −C/A = δp/sin δ for both fields. The intervals are disjoint. Even freeing the neutral speed cannot solve these two equations.

The common phase of a sweep disappears from the measured half-gap. If one nevertheless adds one common energy offset to the positive branch, the last column excludes it at the neutral speed. Allowing both an offset and an arbitrary speed fits the two nominal curvatures at b ≈ .000011147 radians per sweep and c² ≈ .50024143, which fails the neutral test. A separately measured background-dependent reference would be another comparison. No absolute mass is assigned here.

## A separate test of nonlinear variables on an extended band

The following is a **source calculation only**. Assume the repeated stencil out to |k| ≤ .107, beyond the .1 band of the small-error comparison. Ask for an exact quadratic dispersion for all three preparations after a single, possibly nonlinear change E(ω), P(k), with E² strictly increasing on the positive branch. The same P must serve every setting. Set

    x = (1−cos k)/2,    F(x) = E(acos(1−x))²,
    Aᵢ(x) = dᵢ + 2pᵢ x,     dᵢ = 1−cos δᵢ.

Use i = 1,2 for f = −1,0. The neutral comparison has 1−cos ω = x exactly in the source. Subtracting the neutral dispersion eliminates the momentum term. Thus F(Aᵢ(x))−F(x) must be constant for each i. Starting at zero and composing in both orders would give equal F values, hence A₁(A₂(0)) = A₂(A₁(0)). Only x = 0, d₁, d₂ are needed. The latter two correspond to |k| ≈ .03536842 and .10612104.

The registered formula dᵢ = pᵢ Dᵢ²/(2g²) instead gives

    d₁(1−2p₂) − d₂(1−2p₁) ≈ 6.1195 × 10⁻¹¹.

The two predicted angular frequencies differ by about 7.75 × 10⁻¹⁰ radians per sweep. Their three-return sums at count four differ by less than 3 × 10⁻¹⁰, below the 3 × 10⁻⁹ error allowance for one sum. Neither pitch was run. This excludes exact separable redefinitions on that extended source domain only. The calculation gives no such nonlinear exclusion from the measured small band alone.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_30
.venv/bin/python -B -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_shared_ruler"
~~~
