# What would a de Sitter vacuum buy for the entropy test?

**It would fix the radial calibration.** For a round ball of areal radius r and vacuum clock ratio q, a unit change of proper volume moves the reference area by 2q/r. Observers could test fixed-volume stationarity while keeping the **area** of their actual survey fixed. They would still need the change of enclosed volume on changing the source, or a proof fixing the equivalent area response.

[Forecast and recorded slopes](cap_stationarity.json) · [Calculation](cap_stationarity.py) · [Checks](test_cap_stationarity.py) · [Finite identities in Lean](CapStationarity.lean) · [Entropy at C](cap_budget.md) · [Separate Level 3 stress test](cap_stress.md)

## What is conditional

Take one observer C and a stationary, spherically symmetric reconstruction on a common domain. Assume the vacuum comparison has independently established the same horizon scale R, shell areas, clocks and radial returns. A proposed screen fraction s labels a ball with x=r/R=√s and lapse q=√(1−s). Its round spatial metric must also have radial proper length R dx/q. No local clock ratio alone establishes that last statement.

The [Einstein paper's stationarity theorem](../../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1031-L1061) and [Lean implication](../../../../../Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40-L66) take a *two-sided* differentiable family at fixed proper volume. They need a local upper bound on S+ηA depending only on volume, with equality at the reference, or a separate proof of the first variation. The [finite completion identity](cap_budget.md) tests the entropy side. The exterior term must still equal calibrated area up to a term depending on volume for the argument to carry over. For context, [Jacobson's equilibrium argument](https://arxiv.org/abs/1505.04753) likewise uses a maximum at fixed volume as an extra hypothesis.

## 2b · A fixed-area route

Keep the **reference** R fixed as the unit for all nearby trials. Use a=A/(4πR²), v=V/(4πR³), α=4πR²η. In the vacuum

    a₀=x²,   v₀=∫₀ˣ y²/√(1−y²) dy=(asin x−xq)/2,
    k=da₀/dv₀=2q/x,      dA₀/dV₀=k/R.

Use 0<x<1. k follows by differentiating the two functions of x. At half area k=2. Independently measure b=dS₀/dv₀ by slightly moving the reference boundary. The formula for the clock gives no value for b.

For any admitted first variation subtract a radial displacement that cancels the measured change δv. This is justified on a smooth family with movable boundary since dv₀/dx>0. It must be possible to make that adjustment on the **same** region and preparation. The fixed-volume residual is

    (δS−b δv) + α(δa−k δv) = δS + α δa − (b+α k) δv.

Adding any radial displacement to the initial trial cancels out. This is [checked in Lean](CapStationarity.lean). In particular, hold the measured shell area fixed and use D=δv at that fixed area. The full first-order test becomes

    δS = β D,        β=b+α k.

Thus the vacuum removes one calibration. Omitting the reference entropy slope would change the test unless the chosen entropy has that slope zero. For a finite family of variations measure a spanning set, including signs, and propagate the calibration errors. A comparison along one direction proves only that direction.

## 2a · A prediction from four existing readings

Use [the B,C,D words](guide_entropy.md) of the seven-holder follow-up on `20261203-electric-seams-v1`, `level202-r3000`, seed 2026120202, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Each holder counts its own writes including waits. Compare [the X/7 and Y/7 changes](guide_balance.md) on fresh copies about the supplied half-quiet reference. The BCD entropy derivative is −ln(5/3) times the change of the probability of three identical signs. In the [finite grouping of the exterior reports](cap_budget.md) the mean log dimension has the opposite derivative. The full grouped entropy has zero derivative. Neither compares proper areas. Put h=ln(5/3)/7 ≈ .07297509 nats.

| Stop | Measured entropy derivative X | Measured entropy derivative Y | Required volume response at fixed area |
|---|---:|---:|---|
| Five | h | 0 | D_X nonzero and D_Y=0 |
| Six | h | h | D_X nonzero and D_Y=D_X |

These predictions require the named word entropy to represent the tested regional entropy on the same surveyed ball and the reference to qualify as its equilibrium. Within each stop the same β must apply to both changes. The nonzero X slope forces β≠0. If β is also the same across stops, D_X must repeat. With absolute residual ≤e on each slope, |β D_Y|≤e at five and |β(D_X−D_Y)|≤2e at six. The prediction of a nonzero response is discriminating only with e<h and adequate geometric resolution. Independent calibration is still required for the magnitude and sign of β. A passing ratio does not determine Newton's constant.

The four derivatives are calculated v4 records. There is **no** measured area, volume or radial echo on those same perturbed balls in the [receipt](cap_stationarity.json). The BCD group is a proposed region selected in the local chart. The selected reference has no established vacuum identification. Neither a horizon-sized ball nor any specific cap fraction has been assigned to those three holders. For the survey each arm must admit a stationary comparison or a proved conversion to one. A changing source during the light flight could spoil it.

## How to measure D without assuming the perturbed metric

At each independently surveyed area fraction y² let a stationary relay compare its own clock with C and record q(y). Have C time an identified radial return T(y), correcting for the measured turnaround. Write u=cT/(2R). Under direct radial propagation in a regular static metric the proper length element is R q du. Therefore v=∫₀ˣ y² q du. One needs only the area-weighted integral of the change. A direct calibrated volume measurement can supply it too.

Differentiate at fixed area labels and integrate by parts around u₀=atanh y. Write q₀=√(1−y²). Then

    D = x²q₀(x) δu(x) + ∫₀ˣ [y² δq(y)/(1−y²) − y(2−3y²) δu(y)/q₀(y)] dy.

This uses one endpoint reading and two weighted means. For x²≤2/3 both weights are nonnegative before the minus sign. Normalize them to sample interior relays. Their integrals are atanh x−x and x²q₀(x), respectively. Uniform absolute errors ε_q, ε_u on the derivative profiles contribute at most (atanh x−x)ε_q+2x²q₀(x)ε_u. Add sampling, shell placement, clock, differentiation and scale errors separately. Outside this range split the second weight at its sign change. A finite list of shells needs independently bounded quadrature or a restricted profile family.

## Control that keeps the clock rates and the outer echo

Take the half-area ball and leave **every** area label and lapse unchanged. Multiply the vacuum radial length element by

    1+t(A y²+B y⁴).

Here A,B are profile coefficients and t is a small signed dial. This is a regular positive metric near the centre for small |t|. It is a geometric control with no assumed field equation. Choose B=1 and A=−I₂(x)/I₁(x), with I₁(x)=atanh x−x and I₂(x)=I₁(x)−x³/3. At x=1/√2, A≈−.32373162. The change of u(x) is t(A I₁+B I₂)=0 exactly. Nevertheless per unit t the volume v changes by **+.001856332** and the fixed-volume area a by **−.003712664**. The checks integrate the metric independently and actually move the boundary to match the old volume.

An inner return at quarter area changes by **−.016644961** in cT/R per unit t. Within this two-parameter family the two returns suffice. For changes U in cT/R per unit dial,

    D ≈ .1593018884 U_half − .1115251596 U_quarter.

The ratio I₂/I₁ is the weighted mean of y² up to x under weight y²/(1−y²), strictly increasing with x. Thus the two rows are independent. If both returns have absolute derivative error ε their contribution is below .271ε. The [interval check](test_cap_stationarity.py) certifies the signs. This example tests resolution. It gives no empirical value for either return.

## Which gravity claim follows?

A calibrated vacuum fixes the background curvature. A source-dependent comparison establishes a different premise. An independent theorem identifying the measured completion change with η times the fixed-volume area change would also discharge that premise without resolving the last echo. The [finite cap calculation](cap_curvature.md) identifies the common radial weight. A matched stress comparison, conservation, the geometric survey and error hypotheses remain necessary. The [separate Level 3 test](cap_stress.md) cannot supply BCD's stress. [An attractive inverse-square reading and a joint clock and bearing prediction](../GRAVITY.md) require the corresponding source, propagation and exterior conditions.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.cap_stationarity"
.venv/bin/python -B -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_cap_stationarity"
(cd Lean && lake env lean -DwarningAsError=true ../model/candidate_laws/reciprocal_seam_v4/openwave/row_26/CapStationarity.lean)
~~~
