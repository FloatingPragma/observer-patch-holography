# Removing the unknown interior with two entropy comparisons

**Two nested balls can fix the exterior mass length without a density profile inside the smaller ball.** One annulus can do it if the entropy balance applies to the annulus itself. These are conditional inferences on supplied geometry. The [finite entropy comparison](finite_surplus.md) on the three v4 holders has yet to be identified with such regions.

[Calculation](annular_mass.py) · [Calibration and controls](annular_mass.json) · [Checks](test_annular_mass.py)

## Two balls

Use Inner and Outer from the [clock and bearing comparison](../row_27/exterior.md). Survey circumference to identify spherical boundaries of area radii R and 2R on one static slice. Assume the spatial metric in the intervening region has radial element dr/√(1−hR/r) with one unknown 0 ≤ h < 1. This follows from the [spherical rest equation](../row_27/exterior.md#what-two-directions-give) in vacuum with zero cosmological term. The mass length is hR/2. The calculation requires neither the interior equation nor a lapse.

For each ball independently prepare a flat comparison at **the same proper volume**. For each of those two pairs assume the entropy plus η times the boundary area agrees within a stated tolerance. Include any difference of entropy ceilings, saturation slack, volume mismatch and calibration uncertainty. With A = 4πR² and x₁ = 1, x₂ = 2 this means the measured entropy gain over the corresponding flat ball, divided by ηA, brackets

    dᵢ = (Aflat,ᵢ − Aᵢ)/A,      Aᵢ = xᵢ² A.

The flat radii are therefore R√(xᵢ²+dᵢ). Subtract the two matched volumes in units of 4πR³/3. The entire interior cancels, leaving

    (4+d₂)^(3/2) − (1+d₁)^(3/2) − 7
       = J(h) = 3∫₁² x²[(1−h/x)^(−1/2)−1] dx.

For a lower estimate take the lower d₂ and **upper** d₁. Two lower bounds cannot be subtracted. This calculation uses no additivity of the ball entropies. It also shows why independently measured flat radii already give a geometric control. Inferring the entropy gains from those same radii would lose the test of the entropy premise.

J starts at zero and J′ = (3/2)∫₁² x(1−h/x)^(−3/2) dx ≥ 9/4. Thus the contrast determines h uniquely when a solution exists, with inverse error at most 4/9 times the contrast error. The receipt inverts only the supplied comparison intervals, with no knowledge of the input h. For 0 ≤ h ≤ .05 it uses rational bounds on J. The first three terms are 9h/4 + 9h²/8 + (15/16)h³ ln 2. Use 1/2 < ln 2 < 1 and bound the positive tail by 7h⁴/(1−h) since the binomial coefficients are at most one.

## One annulus requires a stronger premise

Instead match the proper volume of the annulus to a flat annulus of radii aR and bR. Measure a independently. Assume a common ceiling and saturation for these regions, with η times the **sum** of both boundary areas and all other contributions controlled. A finite ball balance alone does not imply this. The normalized entropy gain now estimates

    β = b²+a²−5,     J(h) = (5+β−a²)^(3/2) − a³ − 7.

For equal inner areas a = 1, β = (8+J)^(2/3)−4. Its derivative is at least 3/4 on the stated nonnegative branch. Indeed 8+J is one plus an integral of positive log-convex functions of h. Hölder's inequality preserves log convexity of the sum, so (8+J)^(2/3) is convex and its initial derivative is 3/4. Inversion costs at most 4/3 times the gain error. This experiment can use one signed gain even when the inner areas differ, provided a and its uncertainty enter the formula.

## A failure of the outer comparison alone

For a calibration let r = xR and place a uniform density core inside sR with vacuum outside. Use 1−f = hx²/s³ within the core and h/x outside it. The resulting synthetic gains have these values. The intervals include .00001 absolute error per normalized comparison, including rounding.

| h | s | Inner gain | Outer gain | Two-ball h interval | Equal-inner annulus h interval |
|---:|---:|---:|---:|---:|---:|
| .010 | 1 | .002009775 | .008538555 | [.009980023, .010019903] | [.009986631, .010013294] |
| .009 | .609833416 | .003522053 | .008538555 | [.008980043, .009019906] | [.008986664, .009013285] |

The outer comparison can match **exactly**. Its volume excess in the same units lies between B = h(3−9s²/20) and B/(1−3h/(2s)). Integrate the linear term in 1−f for the lower estimate. For the upper estimate bound its multiplier by the maximum derivative relative to the initial one, (1−h/s)^(−3/2) ≤ 1/(1−3h/(2s)) here. At h = .009 the upper estimate for s = 1 is below the first core's lower estimate. The lower estimate at s = 1/2 exceeds the first core's upper estimate. Continuity gives the matching core.

With the [additional exterior premises](../row_27/weak_exterior.md) the inferred h can predict held clocks, bearings and [release averages](../row_27/weak_exterior_release.md). The comparison alone does not establish propagation, the vacuum hypothesis or the conversion of independently measured material energy to mass length.

Replay from the repository root with `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.annular_mass`. All numerical entries except the unit use a scale of 10⁹.
