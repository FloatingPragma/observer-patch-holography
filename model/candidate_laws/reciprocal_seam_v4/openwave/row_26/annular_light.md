# A pulse between the same two stations and back

**The compact field predicts a longer round trip and smaller launch and arrival angles if its measured energy supplies the static exterior.** The ratio of the two source responses is two. The ratio of an angular change to a clock change also tests the lapse without fitting a mass. The optical predictions require extra geometric premises.

[Field and area comparison](compact_current.md) · [Independent exterior conditions](../row_27/exterior.md) · [Predictions](annular_light.json) · [Calculation](annular_light.py) · [Independent shooting test](test_annular_light.py)

## 2a · Which comparisons set the prediction?

C and D use the same [compact scalar preparations](compact_current.json), including both signs. Take the slopes Y of regional entropy above vacuum in the effective field protocol. Set the horizon length to one and q(r)=√(1−r²). The two apertures i=1/4 and j=3/8 give

    Xᵣ = r Yᵣ/(2π),     N = (Xⱼ−Xᵢ)/(q(i)−q(j)),     E = Xᵢ+q(i)N.

Use these inputs only. The source identity Xᵣ=E−q(r)N predicts the held slope at 1/2 as 23.897857 wide and 47.814535 narrow. Both agree with the independent central clock integral. The regional readings here are effective predictions under supplied field apparatus. They are not archived optical observations.

## 2b · Transfer to two other radii

Assume the **same physical regions**, a common positive area coefficient η and fixed-volume stationarity at both calibration radii. Their difference [fixes an annular mean](compact_current.md#2b--testing-the-same-pulse-with-a-curved-ruler). Independently require a static spherical vacuum exterior spanning both the calibration annulus and the whole optical path, including the lapse relation. With source parameter t, the metric through first order is

    ds² = −A² dT² + dr²/F + r² dΩ²,
    F = 1−r²−2μ/r,     A ∝ √F,      μ(0)=0,      η μ′(0)=E/4.

This uses the independently conditional vacuum result to transfer a constant μ across the annulus. Two entropies alone do not fix that profile or the lapse. A common nondispersive null calibration, static stations, an identified common angle and negligible probe and support stress are also required.

Inner at areal radius u=.28 aims at Outer at v=.40. They hold their angular separation Φ fixed across preparations. In the blank, choose the outward launch sine .40. This fixes Φ=.1327745643 radians. On each arm measure the launch angle θᵤ needed to reach Outer and the incidence angle θᵥ there, both relative to the local outward radial direction. Outer immediately reverses the spatial momentum of the tagged probe. Inner measures the whole proper interval D from emission to return. Unknown turnaround must be bounded or separately calibrated. No distant clock synchronization enters D.

In the blank choose the static time normalization A=q. The launch at T=−.16 relative to the compact slice and the return both fit in |T|≤.20. The round-trip coordinate duration is bounded by 2(atanh v−atanh u)/√.84 < .297 since the local sine decreases. The shell has zero support there as m★[1−exp(.20−atanh u)] exceeds both widths. Either orientation of the background static clock fits this symmetric window. Strict margins persist for small smooth changes. The empty field interval by itself does not establish a static metric.

## Holding the endpoints fixed

Write B for angular momentum per Killing energy and integrate from u to v. For the direct outward ray the local sine, angular rate and coordinate time rate are

    s = BA/r,     H = s/(r√F √(1−s²)),     G = 1/(A√F √(1−s²)).
    Φ = ∫ H dr,       D = 2 A(u) ∫ G dr.

For the following derivatives use μ as the variable at zero. Let h=∂ log √F=−1/(r q²), l=∂ log A and b=∂ log B. Differentiating Φ at fixed endpoints gives

    W = H/(1−s²),    b = ∫(H h−W l) dr / ∫ W dr,
    ∂θᵣ = tan θᵣ (b+l(r)).

The denominator is positive and s stays below one, fixing the nearby direct branch. In the derivative of D the term G s²(b+l)/(1−s²) equals B W(b+l). Its integral is B∫H h dr=∫G s² h dr. Hence

    ∂D = 2 A(u) ∫ G [l(u)−l(r)−(1−s²) h(r)] dr.

A constant shift of l cancels in all three readings. For A proportional to √F the changes per unit μ are −1.517702, −.715289 and +.682113. Multiplying by the two regional inferences gives these predictions, in radians and horizon time units.

| Comparison | η μ′ | Launch angle | Arrival angle | Proper round trip |
|---|---:|---:|---:|---:|
| Blank values | — | .411517 | .270608 | .276376 |
| Wide, η times t derivative | 3.550542 | −5.388662 | −2.539664 | +2.421870 |
| Narrow, η times t derivative | 7.101083 | −10.777325 | −5.079328 | +4.843740 |

**Control.** Multiply the lapse by exp(μr), leaving every spatial reading unchanged. This violates the assumed vacuum lapse equation. The observable

    δ log(sin θᵥ / sin θᵤ) / δD

changes from 1.318048 to 1.531477 in inverse horizon times. The angular numerator can also be read as a fractional change of the pulse spacing ratio. The source scale and η cancel for a resolved nonzero response. Relative errors up to 3% on the numerator and denominator separately still separate these two predictions. Absolute bearing, endpoint, timing and source errors would have to fit that budget.

The [checks](test_annular_light.py) shoot a null Hamiltonian trajectory to the blank angular endpoint, read the local radial and transverse momentum, reverse at Outer and solve the return. Centred differences at μ=±10⁻⁵ and ±5×10⁻⁶ agree with the derivatives to relative tolerance 10⁻⁷. Negative μ here checks differentiation only. The tests also vary the constant time normalization. This is numerical verification under the assumed geometry. No physical clock response, light bending or calibrated gravitational strength has been extracted.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.annular_light` from the repository root.
