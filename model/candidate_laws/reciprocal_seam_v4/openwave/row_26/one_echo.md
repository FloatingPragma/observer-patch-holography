# Can a radial survey and one echo force an inverse-square pull?

**Yes, conditionally.** With two sign conditions in a static spherical geometry, one ruler comparison and one timed return can replace the assumption of an exact vacuum exterior over the tested interval. Exact agreement forces inward acceleration proportional to 1/r² and predicts both a clock ratio and light bending. With finite error the release prediction concerns averages. A thin intervening layer can reverse a single release.

[A stronger pointwise bound](local_pull.md) dispenses with the timed return if two integrated curvature bounds are independently established.

**Scope.** A Level 1 colour measurement **(2a)** supplies a conditional range for source strength. The two surveys concern the spacetime shared by observers, or objective reality **(2b)**. Neither survey has been supplied by that run. The following is a test of the implication, with explicit passing and failing controls.

[Bounds](one_echo.json) · [Replay](one_echo.py) · [Independent integrations](test_one_echo.py) · [Same interior, different exterior](same_interior.md) · [Finite stations](rigidity.md)

## Set the strength independently

Use the [one-percent source](flat_strength.md), a prepared follow-up on 0–16–12, Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. Its simulated repeat and contrast are .69382145 and .20926783. Retain the interior hypotheses, including the disputed zero-offset area calibration, flat reference, proper tick and energy units, regular centre, nonnegative density, radial null convergence, central lapse minimum, clock bound z≤129/128 and regional rest balance with G=1/(4η). Here R is the changed area radius.

Let J=GE/R for proper energy E. From the [interior identity](echo_energy.md#eliminate-the-unknown-radius), the radial slope y=dr/dℓ at the rim is at least 1−J. Throughout the interior y≥(1−J)/z. Active mass M is the integral of y against proper energy. Thus

    J(1−J)/z ≤ u = GM/R = (1−y(R)²)/2 ≤ J−J²/2.

Using the bounds on J from the repeat and contrast trials gives **.00657738 < u < .01692114**. No exterior pressure enters. The [long interval](rim_tide.md) already challenges smooth interiors under extra pressure and density assumptions. The [area ambiguity](product_zero.md) remains. The range illustrates required sensitivity. A test with one part per million tolerance requires independently narrowing u or propagating its uncertainty. Never select u by fitting the echo, acceleration or bend.

## Two comparisons in the common geometry

Use the [static spherical description](../row_27/exterior.md) with x=r/R, f=y²>0 and lapse N normalized to one at x=1. Assume a common geometry for rulers, static clocks, light and geodesic probes. Match the rim without a surface mass. On 1≤x≤2 require two differentiable nondecreasing functions

    m=x(1−f)/2,      D=log(N√f(1)/√f),      m(1)=u, D(1)=0.

These inequalities express nonnegative rest curvature and radial null convergence via the radial identities. They need independent justification on this law. Define f₀=1−2u/x, y₀=√f₀. Compare circumference radii and the total proper radial length L in units R on [1,2]. Then time a direct radial return from 7R/4 on the rim clock. Remove independently known delays and divide the proper interval by 2R√f(1) to obtain T. All units have c=1. The tests are

    L = ∫₁² dx/y ≤ ∫₁² dx/y₀ + δL,
    T = ∫₁⁷⁄⁴ exp(−D) dx/f ≥ ∫₁⁷⁄⁴ dx/f₀ − δT.

For zero tolerances the first comparison forces m=u everywhere since y≤y₀. The second then forces D=0 through 7R/4. Each statement follows from continuity and a nonnegative integrand of zero integral. A probe released at rest measures its initial inward area-radius acceleration j=−d²r/dτ² in its own proper time. The radial geodesic equation at release gives

    R j = f (log N)′ = f′/2 + f D′ = u/x²,      hence j = GM/r².

Here the prime differentiates in x. This specifies the radius readout. A station measuring acceleration in local proper distance would get a different factor. The exact geometry over this interval also gives the [clock and ray predictions](../row_27/exterior.md).

## What finite accuracy buys

For x≤7/4, integrate 1/y−1/y₀ from x to 2. Its derivative with respect to m at radius t is 1/(t y³) ≥ 1/t. The tail thus costs at least (m(x)−u)/8, so m−u≤M₀=8δL. For δL=δT=10⁻⁶ the stated source interval gives y≥b=.98 there. Hence

    ∫₁⁷⁄⁴ (1−exp(−D)) dx/f ≤ δT + 2δL/b.

This uses 1/f−1/f₀=(1/y−1/y₀)(1/y+1/y₀). The interval [3/2,7/4] of width 1/4 bounds D through x=3/2. With a=4(δT+2δL/b), monotonicity gives exp(−D)≥1−a and D≤a/(1−a).

Choose releases uniformly in area radius on each of [1,6/5] and [6/5,3/2] on fresh trials. Multiply each mean Rj by its interval width. The target in each is u/6. Integrating the equation above, the error is the endpoint difference of −(m−u)/x plus the integral of f D′. Its absolute value is at most M₀+a/(1−a). Both integrals exceed .001076 and the larger is less than 1.038 times the smaller. Constant positive acceleration gives a ratio of 1.5.

A control with u=.01, D=0 and m rising by 5 × 10⁻⁷ across width 10⁻⁵ about x=1.25 passes both surveys. Interpolate by 10t³−15t⁴+6t⁵ for t in [0,1], constant outside. At the midpoint Rj=m/x²−m′/x is below −.06. The thin layer reverses that particular release. No separate pressure bounds were imposed.

## Hold back a clock and a bearing

Launch two tagged direct pulses at sine s=1/2 toward the station at x=3/2. Its ratio Z of received to emitted proper intervals exceeds 1.0022 since

    Z² ≥ [1−4(u+M₀)/3]/(1−2u).

Assume the same path, unchanged latency and the local angle convention of the [bearing comparison](../row_27/exterior.md#why-a-local-bearing-alone-misses-part-of-the-effect). The sine q=sN/x stays below .511. For q₀=s/x we have q²≥q₀²(1−2M₀/f(1)) and q/y≥q₀/√f(1). Therefore

    dΦ/dx = q/(xy√(1−q²)) ≥ (dΦflat/dx)/√(1−2u+2M₀/3).

The flat angular sweep exceeds 1/6 and the final angle increases by at least (Z−1)/3. The resulting full bend exceeds **.00182 radians**. This is a joint prediction conditional on the same surveys. No Level 1 observer has supplied the required independent radial ruler, direct return or angular apparatus.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.one_echo"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_one_echo"
~~~
