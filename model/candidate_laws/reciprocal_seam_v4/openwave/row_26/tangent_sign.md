# Which local entropy bounds could fix the release?

**With the full optical profile and two anchored rims, a sign in a direction tangent to the sphere suffices.** Even correct one-sided inequalities in *every radial boost* leave a counterexample. A third anchored radius gives a simpler option using only local rest balls.

[Optical hypotheses](turn_band.md#when-one-sign-proves-the-pointwise-result) · [Direct metric checks](test_tangent_sign.py) · [Local ball comparison](pressure_balance.md)

## 2b · A transverse comparison in the same empty collar

Keep the [compact pulse](pulse_curve.md), weighed by D, its independently fixed strength T=E/(4η), and Inner and Outer's complete optical comparison in the same stationary spherical exterior. Match both rim radii u,v and the optical targets **including the endpoint ratio**. In unit de Sitter coordinates write q²=1−r². By [the optical calculation](turn_band.md), every remaining first-order difference from the target is a conformal change by exp(2tψ), restoring areal coordinates, with ψ(u)=ψ(v)=0. Its contribution to the spatial response is

    m−T = −r²q²ψ′−r³ψ = −r²q³(ψ/q)′.

At each radius let n be the unit rest direction and e a unit spatial direction tangent to the sphere. Write G for the Einstein tensor in the matched orthonormal frame, subtracting the same reference. Spherical symmetry gives zero mixed n,e term. The target m=D=T has no exterior Einstein variation. For the remaining variation

    δGₙₙ = 2m′/r²,          δGₙₙ + δGₑₑ = −2ψ′/r.

Indeed the null contraction of the conformal change is −2 times the Hessian of ψ on n+e. Its two diagonal terms are rψ′ and q²ψ′/r. Background terms proportional to the metric cancel. The [checks](test_tangent_sign.py) differentiate the full polar components separately.

Thus either weak sign of this sum throughout the band makes ψ monotone and forces ψ=0. This predicts m=D=T and the additional inward acceleration T/r². It fixes differences of the enclosing entropy balances. Absolute balance still requires a reference value.

## The entropy premise

For each finite a use local geodesic balls in direction U=√(1+a²)n+a e. Apply the [fixed-volume small-ball comparison](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L126-L160) on the same drive, matched frames, physical areas and proper volumes, with zero leading matter term in this open collar. First take the drive derivative, then shrink the ball at fixed a. Require controlled remainders after normalization by 4πℓ⁴/15 and a common vacuum subtraction. With b the limiting normalized derivative of entropy plus η times area,

    b(U) = −η [ δGₙₙ + a²(δGₙₙ+δGₑₑ) ].

With two anchored radii, either of the following suffices.

* At any one nonzero a, establish one common sign of **b(U)−b(n)** throughout the band. Separate upper bounds on the two terms do not order them.
* Prove an [attained right-sided ceiling](SteadyBounds.lean#L13-L35) for those local balls for an unbounded sequence of tangential boosts at each radius. A bound on entropy plus η times physical area depending only on fixed proper volume, saturated at the blank, gives b(U)≤0. Divide by a² and take the sequence limit **last**. This gives δGₙₙ+δGₑₑ≥0. Errors in b(U) must be subquadratic in a after taking the local limits.

**With one more measured rim** inside the band, require the predicted optical radius ratio to Inner at its independently surveyed areal radius. Then ψ vanishes there too. The same right-sided ceiling just on every local rest ball gives m′≥0. On both adjacent subintervals the [positive-weight mean](spatial_band.md) of m−T vanishes by the first equation. A continuous nondecreasing m must therefore equal T throughout. Alternatively, a [saturated two-sided path](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L38-L55) on the local rest balls gives m′=0 directly and needs only the two rims.

**Control.** Take u=1/4, v=1/2 and ψ=(r−u)(v−r)/r. This preserves both optical targets. Yet δGₙₙ=5/r−9/2>0 and the *radial* null change is −2q²ψ″=4q²uv/r³>0. Every radial timelike contraction therefore passes the one-sided sign test. The tangential null change reverses sign, and already at u the tangential timelike change for a²=2 is −1/2. Local release differs from the target. This is a control of the derivative implication only.

The prepared [two-sided field path](pulse_curve.md) controls regional derivatives, with integrated stress estimates. It does not establish the same physical volume, area, admission and saturation on these local cuts. Encoding information on a boundary or bounding its capacity gives no such identification. No full optical match or physical ceiling for this trial is claimed.
