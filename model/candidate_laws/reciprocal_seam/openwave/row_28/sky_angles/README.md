# Do three exact angular matches locate a horizon?

One listener can test a [passing pulse](../passing/README.md) with successive bearings. A [separate coincidence test](../aperture_distance/incidence/README.md) checks the first signals independently of bearings.

[Four signals received by two groups](../aperture_distance/README.md) test the same bearing rule without stationarity or calibrated lengths. The two ratios disagree even with two degrees of tolerance per direction.

**No. A second marker contradicts the distance in each of the three cases.** The observers see exactly the ratio expected for the limiting sky in a round, static vacuum. All three cases mix the same two electric signals in the proportion 3 to 5. Two cases reuse a single source. A triangle made by three of the receiving stations has angles adding to **193.17355°**. Direct light paths in this proposed optical geometry cannot give that reading.

This tests the first electric change as a direction finder. A different reading, including a reconstructed long-wave direction, remains possible. An observer need never reach the horizon for this test.

[Exploratory design](DESIGN.md) · [Signed responses and controls](readings.json) · [Replay](measure.py) · [Scalar implications](Angles.lean) · [Tests](test_angles.py)

## The comparison that would suffice

Take a supported line of three stations with equal optical half-distances d in curvature units. The midpoint is at the centre of the static description. Each observer compares the direction of a common stationary mark with the forward direction along the line. The two ends face the same way. Let θ be the central angle, β₋ and β₊ the end angles and s the mark’s areal radius divided by the horizon radius R. An ideal sky direction is the limit s → 1. A static beacon cannot sit on a null horizon.

Dividing the de Sitter spatial metric by the squared lapse and using r/R = tanh χ gives optical metric R²(dχ² + sinh²χ dΩ²). Direct static light paths follow its geodesics. In the plane of the line and the mark, a hyperboloid representative of the mark is proportional to (1,s cos θ,s sin θ). A boost to the receiver at ±d makes the forward component s cos θ cosh d ∓ sinh d, leaving s sin θ transverse. Their ratio gives

    cot β± sin θ = cosh d cos θ ∓ sinh d / s.

Write (a,m,b) for √3 times the cotangents from left to right. For an oblique mark, m ≠ 0, a > b and nonzero transverse signals,

    G = (a+b)/(2m) = cosh d,    K = (a−b)²/[4(3+m²)] = sinh²d/s²,
    z = s² = (G²−1)/K.

G must exceed 1 for separated stations in this geometry. A Euclidean line gives G = 1. A second mark must return the **same G** independently of its radius. On a round shell of independently surveyed proper area S, z = S/B where B is the horizon area. Thus ΛS = 12πz. One interior mark and its qualified shell would suffice for the [static theorem](../static_cap/README.md). A measured z interval transfers directly at fixed S. Only an exact implication or a limit can give equality to the ideal boundary. The algebra is finite. The interpretation of the bearings, static geometry, centre and area has to be established on the same records.

## The smallest reading on the recorded aperture

Use the [two-cut survey](../quantum_words/survey.py) of 378 owners and 95 faces. The manifest SHA-256 values of release `20261203-electric-seams-v1` are `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47` at radius 3,000 and `c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac` at 7,904. These are simulated follow-ups on agreed enrolments. The chart, unit pulse, equal gains and six 60° detector sectors are supplied. Face numbers refer to the ordered survey. Each station consists of the owners of its six boundary seams. The receipt lists the owner pairs for the principal stations. Face 0 labels a loop. Observer 0 is owner 1597151118. None of the eligible middle hexagons contains that owner.

A sender launches a unit circulation, its reverse or a parked comparison. At the first nonzero change each hexagon reads its six signed side differences pⱼ, taking the response to a positive neighbouring loop as positive. Both ends can compare after correcting their opposite outward signs. The forward axis is side 0. Use the first angular moment of these six readings. Twice its Cartesian components are

    u = 2p₀+p₁−p₂−2p₃−p₄+p₅,    √3 v = √3(p₁+p₂−p₄−p₅).

Then √3 cot β = u/|v|. Require a consistent transverse side on this planar detector. We make no such cut on a general three-dimensional sky. An axial reading, transverse centre or absent moment gives no inversion here. The two flank stations are the opposite neighbours of a middle hexagon. Each adjacent pair shares a seam and responds at launch. There is **no resolved half-flight** with which to validate the optical midpoint. The receipt includes the reciprocal directions along both lines from 41.

With C the signed seam-by-face incidence and w the corner counts, the [registered rule](../../../SPEC.md#declared-construction) at zero initial magnetic displacement gives

    f₋₁ = f₀ = I,    fₜ₊₁ = 2fₜ − fₜ₋₁ − diag(2/(3w)) CᵀC fₜ,    Eₜ = C fₜ.

A source is one column. Integers scaled by 2160ᵗ give the exact responses. The Collider step agrees within 10⁻¹² across both orientations, quiet and mixed launches through t = 5. Time labels here order local readings. A path leaving survey depth 4 and returning needs at least 10 minus the two face depths in moves. Retain t only when t + 1 is strictly smaller, allowing one last move onto the receiving side.

There are 60 regular hexagons, 24 lines and 92 other launch choices per line. Of 2,208 comparisons, 1,674 have no usable protected first moment, 95 fail the direction cuts, 130 reverse the required order, 159 give G < 1 and 34 give G = 1. Of the remaining 116, 97 put the mark outside, 16 inside and three on the boundary. None of the 2,032 tests with **no shared launch seam** gives the boundary. Reversing the line preserves the classification. The controls on known geometries recover an interior, a near-boundary and an ideal mark in either central hemisphere.

| Left, middle, right | Mark | a, m, b | G | z |
| --- | --- | --- | --- | --- |
| 16, 15, 35 | 13 | 13/3, 1, −1 | 5/3 | 1 |
| 41, 16, 15 | 17 | 1, −1, −13/3 | 5/3 | 1 |
| 41, 19, 18 | 17 | 1, −1, −13/3 | 5/3 | 1 |

## Where the exact answer comes from

Each mark touches two receivers at release. The remaining listener sees two adjacent side changes after one step. The ordinary six-corner intermediate face gives 2/(3 × 6) = 1/9. The other path crosses face 5, a merged face with 30 corners and three seams adjoining the mark. It gives 3 × 2/(3 × 30) = 1/15. With x the second amplitude divided by the first, reversing the line as needed, the readings are (1, −1, −1−2/x). Hence G = 1/x and z = 4(1−x)/(1+x) when G > 1. **Exactly x = 3/5 gives z = 1.**

Superpose a second circulation of strength j on loop 0. It touches the merged face on one seam. The two early readings are unchanged, while x becomes (3+j)/5. With j = −1 the inversion gives 12/7 and with j = +1 it gives 4/9. Those pulses have equal quadratic launch energy, since the two loops are disjoint and the initial magnetic displacement vanishes. With j = 2 the result is flat. This is a sensitivity control using two sources. It cannot by itself disprove a single-source reading.

## The independent check on the same baseline

Use a further marker with reciprocal bearings. If the endpoint angles of a baseline against that marker are A and B and its opening at the marker is C, the hyperbolic cosine law gives cosh d = (cos C + cos A cos B)/(sin A sin B). This checks one half-line **without** assuming that the other half is equal.

* For 16 and 15 with marker 38 all three angles are 60°. This gives G = 1.
* For 41 and 16 with marker 19, or 41 and 19 with marker 16, the angles are 120°, b and b. The electric components at the two base vertices are proportional to (14, ±6√3), so b = arctan(3√3/7) = 36.58678°. This gives G = 7/9, below the minimum 1.

Neither returns the required 5/3. No other usable mark on any of the three full lines gives that coefficient either. For the triangle with the angular excess, the smallest nonzero side is 1/45 and each direction vector has norm at least 1/9. At a trigger of 10⁻⁵ and absolute errors ≤10⁻⁶ per differenced side, each direction error is at most arcsin(54 × 10⁻⁶). Even six such errors change the sum by less than 0.019°. This bound covers numerical detection under the specified gains. It does not calibrate the angles on a physical sky.

From the repository root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_28/sky_angles
python -m pytest -q "$p"
python -m model.candidate_laws.reciprocal_seam.openwave.row_28.sky_angles.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Angles.lean")
~~~
