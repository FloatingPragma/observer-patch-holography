# Can light supply the missing radial survey?

**Two comparisons of the same rays recover a spatial distance integral.** One uses only directions. The other times the rays on a single clock. The unknown clock rates along the rays cancel. Under the signs below this integral has a sharp minimum fixed by an independently weighed source. At the minimum one further angle suffices to imply an attractive inverse square and predict a new clock ratio and bend.

There is also a [one-signal test at full strength](#a-single-signal-at-full-strength). The proposed area calibrations predict different detectors firing first.

[Calculated examples](turning_light.json) · [Replay](turning_light.py) · [Independent checks](test_turning_light.py) · [Finite steps in Lean](TurningLight.lean) · [Common gravity tests](../GRAVITY.md)

## 2a · Present observations and the next comparison

The [1% preparation](flat_strength.md) on 0–16–12, Level 1, release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`, gives a repeat frequency of .69382145 and a pooled signal contrast of .20926783. Its [paired intervals](../row_27/paired_lapse.md) agree in continuing counts. These are simulated follow-ups.

**Proposed survey.** Keep the same source. Identify a stationary inner surface of areal radius R and an outer one of radius 2R by independent circumferences. At the outer surface A launches an identified signal inwards with local sine b. The outer receiver B records its direction and returns it on the reverse path. For each setting record

* Φ(b), the unwrapped sweep between A and B about the centre, measured by the stations independently of flight time,
* T(b), half the elapsed proper time at A after removing calibrated delays, in units 2R/c.

Identify the smallest b at which the path turns at or outside the inner surface. Call this grazing sine q. Determine it by a separate inner marker comparison. Reject an interpretation that cannot account for both endpoint sines, both equal to b by angular momentum conservation. Require direct reciprocal propagation, including a check of unchanged delays and any perturbation by the markers. This survey has yet to be realized on that preparation. [Equal count radii on another source](../row_27/rim_bearing.md) have a specific direction test to pass.

## 2b · A spatial integral with two readouts

Assume one static spherical geometry with y=dr/dℓ>0 for proper distance ℓ, and positive lapse N in any common time coordinate. Put x=r/R, U=1/y and

    w=x N(2)/(2N(x)),   q=w(1),   α(w)=U/(1−xN′/N).

Assume w has strictly positive derivative throughout this annulus, with bounded piecewise smooth coefficients. Then w goes from q to 1 and α dw/w=U dx/x. Require null signals of this geometry, transparency and the same single-turn branch. A local ray sine is b/w. Resolving its tangent into radial and angular parts gives

    Φ(b) = 2∫ᵦ¹ α(w) b/[w√(w²−b²)] dw,
    T(b) = 2∫ᵦ¹ α(w) w/√(w²−b²) dw.

Let S=acosh(1/q), b=q cosh s. The two spatial measurements agree,

    P = ∫₁² U dx/x
      = (1/π) ∫₀ˢ Φ(b) ds
      = (1/π) ∫₀ˢ T(b) (1−s tanh s)/b ds.

Here both s integrals end at S. Substitute ds=db/√(b²−q²) and exchange the positive integrals. For each w>q use b²=q²+(w²−q²)sin²θ. The inner integral of 2b db/[√(w²−b²)√(b²−q²)] is π. All dependence on the local frequency shift cancels.

For the time equality subtract bΦ from T. Direct integration gives T(b)−bΦ(b)=∫ᵦ¹ Φ(v) dv. Thus T′=bΦ′, with endpoint limits supplied by the integrals. Integrate by parts first against s, then against s/b. At b=1 both signals vanish, at b=q the weight s vanishes. Retain the negative part of the time weight. With times in local units, the time integral divided by the angular integral estimates 2R/c in those units. A common grazing bias can move both integrals together. Their agreement does not verify q.

## What would establish the force

Let m=x(1−y²)/2, u=m(1)=GM/R and y₀(x)=√(1−2u/x). Predict u in advance from the [interior energy and area](one_echo.md#set-the-strength-independently). Keep the unfitted G=1/(4η), the fixed volume, proper energy and action calibration and their uncertainties. With the zero-offset hypothesis the trial gives .00657738<u<.01692114. This range alone is too broad for a precision match.

Assume m and log(N/y) are continuous through both endpoints and nondecreasing. Include all boundary contributions. The [two signs](../row_27/exterior.md#what-two-directions-give) require nonnegative rest curvature and radial null convergence. They allow both of the [exteriors with identical interior records](same_interior.md). Then

    P ≥ P₀ = ∫₁² dx/(x y₀) = log 2 + 2 log[(1+y₀(2))/(1+y₀(1))].

Equality forces m=u throughout by continuity and the positive weight. If also 2q=y₀(2)/y₀(1), then N/y has equal radial endpoints and is constant. A geodesic probe released at rest must have initial inward areal acceleration j on its own clock satisfying

    Rj = y² (log N)′ = u/x²,     j=GM/r².

This avoids assuming vacuum. It requires the stated signs, station geometry and free geodesic identification. The [clock control](turning_light.json) holds y=y₀ but takes N constant. It has the same P with zero pull. It fails the second sign and the required q. A good P by itself cannot establish the force.

**With finite precision.** Allow 0≤P−P₀≤δ=5×10⁻⁷ including source, threshold, branch, integration and detector errors. At t≥x, the derivative of U with respect to m is 1/(t y³)≥1/t. Hence

    (m(x)−u)(1/x−1/2) ≤ P−P₀,     ∫₁² (U−1/y₀) dx ≤ 2δ.

Through x=1.5 the mass error is at most .000003. With radial null convergence, [emit two new outward pulses](one_echo.md#hold-back-a-clock-and-a-bearing) at x=1 with sine 1/2 towards x=1.5. Since w′>0, the local sine q/(2w) stays at most 1/2, so the outward rays cannot turn on this interval. The ratio of receipt to emission intervals exceeds 1.0022, and both rays bend by more than .00182 rad. This test uses neither the surveyed turning paths nor the outer clock. The length bound also gives the [pointwise inverse square within .737%](local_pull.md) through 1.5 if the two integrated pressure bounds there are independently established. The [Lean file](TurningLight.lean) checks the kernel algebra, finite tail and length comparisons and the two critical-sine inequalities below. The optical calculus and physical identifications remain separate.

## A less demanding discrimination

Use H=log(2q)−.7(P−log 2) for the 1% case. At the [stress control's](interior_stress.md) u≈.00973536 the following are synthetic. The two extensions in the middle agree everywhere through the source rim. In the matched extension the last quarter of the annulus has zero release acceleration.

| Exterior | q | P from directions | P from times | H |
|---|---:|---:|---:|---:|
| Flat check, u=0 | .500000 | .693147 | .693147 | 0 |
| Vacuum | .502476 | .698069 | .698069 | +.001495 |
| Matched tension | .501391 | .699995 | .699995 | −.002016 |
| Same spatial metric as vacuum, constant lapse | .500000 | .698069 | .698069 | −.003445 |

For the [vacuum and matched tension formulas](same_interior.md#2b--two-alternatives-for-objective-reality) the separation holds even if u varies independently across its allowed interval. Write Y=√(1−2u)>.98. In vacuum log(2q)≥u/2 and P−log 2≤u/[Y(1+Y)] by rationalizing U−1 and integrating. Thus H>.0009. In the matched case log(2q)=u log(7/4)/(2Y²) and P−log 2≥u log 2. Hence H<−.0012. An error below .0006 on H preserves the signs.

**Example finite budget.** For both exteriors α is nonincreasing. Substituting w=b/cos θ shows Φ decreases with b. Require this monotonicity independently if applying the budget elsewhere. For q≥.49, S<1.4. For a sweep in [0,π] the trapezoid error after division by π on 4096 equal s intervals is at most 1.4/8192 by bounding between left and right sums. On the normalized grid t=s/S require the total error in SΦ(q cosh(St)) at each node ≤1.4·.0002, including the width, grazing threshold and launch errors. Take |error in log q|≤.0004 as well. These bounds give |error in P|<.000261 and |error in H|<.0006 at the specified radius ratio. A different placement requires a new bound. This precision only distinguishes these exteriors. The 72 nodes in the numerical examples illustrate the identities separately.

## A single signal at full strength

Use the [full uniform launch and two area calibrations](strength_sweep.md#two-signals-at-full-strength), with a static transparent vacuum exterior. Here the radial variable is in **flat reference radii** R★. Put k=R/R★, μ=GM/R★, and choose an outer receiver ring at a in [1.9,2.1]. Launch inwards with local sine anywhere in **[.58,.68]**. Place an absorbing detector at the source surface and monitor the outer ring. Give each launch a unique identifier. Count detector failures separately. A missing inner report alone cannot establish an outer return.

The minimum of x/√(1−2μ/x) on [k,a], divided by its value at a, separates penetration below the critical sine from turning above it. The derivative changes sign at 3μ.

* **Zero area offset.** μ>.339264 and k≤1. Because 2μ<k, we have k<3μ<a. The threshold squared is 27v²(1−2v), v=μ/a. This increases through v=1/3, so the threshold exceeds .6906. The **inner detector** receives the tag. This branch has a minimum optical radius outside the source. The preceding monotone survey must not be extrapolated through it.
* **One Planck time per proper tick.** μ<.133 and .986<k≤1. Now 3μ<k. The squared threshold is at most (1−2μ/a)/(a²(1−2μ)), increasing in μ and decreasing in a on this domain. The threshold is below .5698. The **outer ring** receives the returning tag.

The test allows 5% placement error relative to 2R★. It compares which detector makes the terminal record, with no need to synchronize the detectors. This requires independent placement, calibrated emission direction, complete detection and the stated vacuum implication. The preparation has no such certified annulus. Neither result is a detected effect or a fitted value of G.

~~~sh
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$p.turning_light"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_turning_light"
(cd Lean && ELAN_NO_NET=1 lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/TurningLight.lean)
~~~
