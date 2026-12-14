# Which area change would a uniform linear source require?

**The predicted area ratio at full mixing is .838394.** The reciprocal prompt calibration gives .869247. Both pass the same first-order and finite entropy checks. A geometric measurement could distinguish them.

[Calculation](volume_control.py) · [Predictions](volume_control.json) · [Independent volume brackets](test_volume_control.py) · [Two centres](overlapping_balls.md)

## 2a · Fix the source and slope before using a ruler

On the [shared preparations](overlap_reference.md) mix in fraction t of the uniform comparison, 0 ≤ t ≤ 1. On Level 4 the [repeats at 290 and 483](live_source.md) read p = p₀ + t Δp on each link, with p₀ ≈ .223876 and Δp = 4/13 − p₀. The active path duration price changes by 4g t Δp per continuing count. Across each triple the [timed prompt contrast](live_prompt.md) on separate copies gives C/C₀ = 1 + at with a = 3Δp/(1+3p₀). The [regional entropy derivative](patch_charge.md) at release is 2s Δp per unit t, s = ln[(1−p₀)/(2p₀)]. All three triples agree. This is a regional result. The five-holder entropy has its own calibration.

The reciprocal indicator P₀/(1+at) has P₀ = 2s Δp/a. More generally let the reference area in entropy units be P★ = P₀+B for a common offset B ≥ 0, and β = P₀/P★. The area ratio required by entropy stationarity has tangent 1−z, where z = βat. The calculations in the receipt use B = 0.

## 2b · A conditional control geometry

Assume equal proper volume relative to a flat ball of radius R★. Supply a regular uniform-curvature spatial ball with increasing area radius, and assume the dimensionless sectional curvature K in units of 1/R★² is proportional to the measured price increment. This last hypothesis would follow from a uniform rest density proportional to that increment under a static Einstein constraint with fixed coupling and flat zero. It remains a physical assumption. Only the spatial ball is constructed here.

Set w = A/A★. The radial ruler uses x = r/R★ and gives

    1 = ∫₀^√w 3x² dx / √(1−Kx²).

The expansion at zero is 1 = w^(3/2) + 3K w^(5/2)/10 + O(K²). Hence stationarity fixes **K = 5z** throughout this linear family. The integral increases strictly with w, ranging from zero to at least one by w = 1 for 0 ≤ z ≤ .154. This uniquely selects the area given the reference calibration and these assumptions. The corresponding proper radius in units of R★ is asin(√(5zw))/√(5z), with flat limit one. At t = 1 and B = 0 it is 1.057943.

## Why the entire interval passes

Differentiating the volume identity after substituting u = x√(5z) gives

    w + z w′ = √(1/w − 5z).

Use W = 1−z−3z²/7 and L = W+zW′. Through z = .154 both are positive. The exact check expands

    W(L²+5z)−1 = z³(23/7 − 201z/49 − 27z²/7 − 243z³/343) > 0

for z > 0 in this range. Wherever w ≥ W, the derivative of z(w−W) is strictly negative. Since the difference starts at zero, w < W at every positive z. In particular any **convex** area response to this affine contrast with the same tangent stays above the required area, including the offset reciprocal.

Concavity bounds the full regional entropy increase by 2s t Δp = P★z. Thus ΔH + P★(w−1) ≤ −3P★z²/7. Each pair satisfies half the bound using half the area indicator and its own entropy derivative s Δp. This allocation tests two pair readings separately. The linear tangent alone also passes the entropy inequality, so entropy does not select this geometry. At full mixing and zero offset even allowing .147 ≤ a ≤ .154, the two area ratios differ by over .022 across the two uncertainty intervals. No uniform resolution follows for unbounded B.

The supplied mixture and curvature relation give a control for a future ruler comparison. Neither a measured area nor a gravitational mass, lapse or pull follows from the repeat and prompt data alone.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.volume_control"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_volume_control"
~~~
