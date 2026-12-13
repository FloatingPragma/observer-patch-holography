# Can two neighbours alone test the action?

**Yes.** One pulse at their shared cut and a single later reading on each copy suffice. For the positive preparation the first twelve sweep responses admit a stable positive kinetic model. Response thirteen rules out every such model in the class below. The neutral preparation needs twenty-three responses. The same pair and pulse protocol serve both cases.

[Terminal readings](one_cut.json) · [Pulse calculation](one_cut.py) · [Exact inequalities](test_one_cut.py) · [Shorter four-cut test](positive_action.md)

## What the pair records

Use [the two stationary preparations](../row_15/nine_meter.md) on the ten holders of Level 202 radius 7,904. Release `20261203-electric-seams-v1`, manifest SHA-256 `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac`, supplies the archived wiring. This is a simulated experiment with zero exterior, parked faces, all writes, link 8 on electric wait and four continuing counts per sweep.

Only **1557804864 and 1557804352** operate the probe. At launch, phase the common cut 3 by exp(iθF₃). After k whole sweeps read F₃ in thirds with the original orientation. Use the [eighteen phases and inversion](nine_scale.md#one-cut-at-a-time) on separate copies. The receipt lists nine positive then nine negative phases for each k, with means in billionths. The first five slopes rₖ agree with the earlier multi-cut experiment. Allow .000025 per slope including mean errors up to 10⁻⁶, inversion and rounding.

## When does a model first fail?

Test real quadratic actions with constant positive kinetic matrix, symmetric nearest-time coupling in normalized form, no gyroscopic terms, and the same instantaneous port for drive and readout. Allow arbitrarily many hidden coordinates. The [normalized response](positive_action.md#what-a-positive-model-must-predict) has

    rₖ = bᵀ Pₖ₋₁(A)b,    A = Aᵀ,
    P₀ = 1,   P₁ = x,   Pⱼ₊₁ = xPⱼ − Pⱼ₋₁.

Stability requires the spectrum involved to lie in [−2,2]. The excluding inequality even allows the endpoints. The shorter fits have strict stability. Dropping the spectral bound also admits growing solutions. Results below refer to **consecutive prefixes at this one port**, starting at k = 1.

| Launch | First failure with stability | Signed score ± allowance | First failure even without stability | Signed score ± allowance |
|---|---:|---:|---:|---:|
| N | 23 | −5.74858 ± 2.465 | 27 | −29.71932 ± .060 |
| P | 13 | −.11090 ± .015 | 17 | −1.25062 ± .045 |

Every model in the respective class requires a nonnegative score. Write ⟨p⟩ for the linear combination of rₖ obtained by expanding p in Pₖ₋₁. For a real vector v put f = Σ vᵢ Pᵢ starting at i = 0. The stable score is ⟨(4−x²) f²⟩. The unrestricted score is ⟨f²⟩. They must give nonnegative weighted sums over the spectrum. [The two integer vectors per launch](one_cut.py) give the table. The test works on the rounded slopes with integer arithmetic.

For length m define Gᵢⱼ = ⟨PᵢPⱼ⟩, Hᵢⱼ = ⟨xPᵢPⱼ⟩. The identity PᵢPⱼ = Σ Pₖ over k = |i−j|, |i−j|+2, …, i+j follows by recurrence. With d = |i−j|, r₀ = 0 and r₋₁ = −r₁,

    ⟨(4−x²)PᵢPⱼ⟩ = r_{d+1} − r_{d−1} − r_{i+j+3} + r_{i+j+1}.

Thus the error factors per score are at most 4‖v‖₁² for the stable test and m‖v‖₁² for the unrestricted test.

## Why every shorter prefix can fit

For a first failure at 2m+1 take G and H of size m from the preceding 2m readings. For the stable test both 2G±H are positive definite. To certify this in the presence of slope errors, for σ = ±1 use the triangular basis Pᵢ−σPᵢ₋₁ with P₋₁ = 0. In this basis entries of 2G+σH equal

    r_{d+1} − r_{d−1} + σ(r_{i+j+2} − r_{i+j}).

Their operator error is at most 4m times the slope tolerance. For the unrestricted test G alone must be positive definite for this construction. Its error is at most m² times that tolerance. The test subtracts these margins on the diagonal and checks strict positivity by exact elimination.

Take CᵀC = G, A = C⁻ᵀ H C⁻¹ and b the first column of C. Multiplication by x sends each column except the last to the sum of its neighbours by the recurrence, omitting the absent predecessor. Consequently the columns are Pᵢ(A)b. Their ordinary and A-weighted products give G and H. Together these span all degrees through 2m−1 and reproduce the full prefix. For the stable construction 2G±H force −2I < A < 2I. This argument does not iterate an unstable numerical approximation.

The result excludes one action class at the sampled times. The [source-derived signed response and a positive continuous interpolation](cut_action.md) still reproduce the measurements. The test concerns timing and kinetic structure. It gives no absolute rest energy or frequency in seconds.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.threshold_readout
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_one_cut"
~~~
