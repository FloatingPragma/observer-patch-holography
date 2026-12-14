# When does the inverse-square result hold at every radius?

**A single radial length comparison suffices if two integrated curvature bounds hold.** On the source interval below, meeting a length tolerance of one millionth of the rim radius would force inward acceleration within **0.737%** of GM/r² throughout R to 1.5R. The same assumptions predict a clock ratio and light bending. The length, curvature bounds and source calibration remain unverified on v4.

[Conditional bounds](local_pull.json) · [Calculation](local_pull.py) · [Tests](test_local_pull.py) · [Alternative using an echo](one_echo.md) · [Same interior, different exterior](same_interior.md)

## What observers would compare

**2a · Measurements.** Use the [Level 1 preparation and source bounds](one_echo.md#set-the-strength-independently) on 0–16–12 with the same calibration hypotheses. Release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The repeat and contrast do not fix the physical area zero. The following test uses .00657738 < u=GM/R < .01692114 with the stated choice and an independently identified source. Propagate errors in u through the length comparison. The current interval by itself is too broad for the proposed precision.

**2b · Objective reality.** Require an agreed static spherical geometry with x=r/R, r measured by circumference, R the changed rim radius, y=dr/dℓ>0, f=y² and proper radial distance ℓ. A row of stationary observers measures total length in units R between x=1 and 2. Hold back the initial acceleration j of independently released probes, the interval ratio of two signals and the bend of their path. Use a common calibration with c=1 and the [area-radius definition of j](directions.md#what-reaches-the-released-body).

## A length bound and two other inputs

Set m=x(1−f)/2, m(1)=u. Assume m is nondecreasing through x=2. As in the [tail estimate](one_echo.md#what-finite-accuracy-buys), if

    ∫₁² dx/y ≤ ∫₁² dx/√(1−2u/x) + δ,    δ=10⁻⁶,

then 0≤m−u≤M₀=8δ through x=7/4. Use the same geometry for the spatial survey and lapse N. Let s,p,t be the orthonormal time, radial and either angular diagonal component of the Einstein tensor times R²/2. The [spherical identities](../row_27/exterior.md#what-two-directions-give) and radial contracted Bianchi identity give, with H=x²p and derivatives in x,

    m′=x²s,    (log N)′=(m+xH)/(x² f),
    p′=−(s+p)(log N)′+2(t−p)/x,    H′=−x²(s+p)(log N)′+2xt.

For the last identity take the divergence of the mixed diagonal tensor (−s,p,t,t). The lapse contributes (s+p)(log N)′ and the two angles contribute 2(p−t)/x. Require absolute continuity where integrated, including H, and account for any surface sources.

On [1,7/4] require

    ∫ x² |p| dx ≤ M₀,    ∫ x |t| dx ≤ M₀.

For instance |p|,|t|≤s suffice because ∫x²s≤M₀. These are separate physical premises. A route through the [Einstein theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L274-L292) must justify the appropriate stress bounds, normalizations, vacuum convention and errors. An independent curvature survey can also test the inequalities. The length alone cannot establish them.

## Why a thin layer cannot reverse a release here

Put b=.01692114+M₀, F=1−2b and B=max |H| on that interval. At some point |H|≤4M₀/3 by averaging. Everywhere |(log N)′|≤(b+B)/F. Integrate |H′| from that point to find

    B ≤ 4M₀/3 + 2M₀(b+B)/F + 2M₀,    B < .000026948.

A freely released geodesic starts with Rj=f(log N)′. Throughout [1,3/2],

    |x² R j−u| ≤ M₀ + 1.5 B = e < .000048422.

Dividing by the **lowest** allowed u gives the stated relative bound. At zero tolerance and with corresponding zero integrated allowances, the result is exact. The [thin layer](one_echo.md#what-finite-accuracy-buys) passes the length and echo checks but has H=−m′ and 2xt=−m″. Its integrated angular magnitude is .09375, far above the allowance. The constant-lapse control with m=ux obeys |p|=s and t=0 but fails both the length test and the integrated radial allowance.

To isolate the ruler, set m=u+.0002(x−1), p=0 and t=xs(log N)′/2. Then ∫x|t| dx ≤ .0002·.75·.0171/(2·.96) < 8 × 10⁻⁶, so both integrated bounds pass. The length excess is at least .0002(1−log 2) > .000061. At x=1.5 the scaled error is .0001. The curvature bounds alone miss this alternative.

## Clock and light on the same geometry

Emit two pulses at x=1 with local sine 1/2 and compare at x=3/2. Assume direct null propagation, matched identifiers and unchanged instrumental delay. Since (u−e)/x² ≤ (log N)′ ≤ (u+e)/(Fx²), the arrival interval divided by the emission interval obeys

    1.00217 < 1+(u−e)/3 ≤ N(3/2)/N(1) ≤ 1/[1−(u+e)/(3F)] < 1.006.

Along this ray q=N(x)/(2xN(1)) lies between q₀=1/(2x) and .503, so there is no turn. In the [full bend integral](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect), 1/y−1≥u/x and x(log N)′≥(u−e)/x. Thus the angular sweep plus the change of local direction is at least

    (2u−e) ∫₁³⁄² q₀ dx / (x²√(1−q₀²))
      = (2u−e) 2(√(8/9)−√(3/4)) > .00201 radians.

All three predictions use a single radial calibration. No acceleration, clock ratio or bend was used to set G. None of those three readings has been obtained on this preparation.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.local_pull"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_local_pull"
~~~
