# Can the observers distinguish gravity from a change of sky coordinates?

**A cross of four calibrated emitters gives a test independent of the unknown gravitational strength.** Under the [six-holder exterior assumptions](../row_26/six_radii.md), the inferred change of log width ratio is .10989225 times the change in bending angle in radians. A common boost of a flat sky preserves the cross. So does an arbitrary smooth positive conformal rescaling of a flat metric in the narrow-beam limit. The available current readings check the transformation of a sky. They contain no measured image of an independently surveyed cross.

[Calculation](sky_shape.py) · [Readings and predictions](sky_shape.json) · [Independent ray integration](test_sky_shape.py) · [Clock test](echo_depth.md)

## 2a · What the prepared Maxwell comparison measures

Reproduce the order-three directional experiment with latitude cosines −√(3/5), 0, √(3/5), six evenly spaced azimuths per ring, and quadrature weights (5/9,8/9,5/9)π/3 per sample on the respective rings. Two derivative current components per direction are independent centred Gaussian samples with variance six, rounded to 1/256. The generator uses seed 17. These are simulated input records from the prepared free-field comparison, separate from the six-holder release. The [receipt](sky_shape.json) includes all 36 values.

With speed β=.6, azimuth φ and latitude cosine z, contract each pair with

    γ√w/(4π^(3/2)) (β z sinφ, β cosφ−√(1−z²)).

This is the boosted electric component in the supplied transverse bases. It returns **−.2534449092**, agreeing with the independently transformed observer. The worst-case input rounding contribution is .00153825 or less. Shifting the flat list one place gives −.2042214453. Shifting within each ring gives −.1278961527 with the original analyser held fixed. The latter change is compatible with perfect agreement of all purely angular cross ratios. Identical independent current statistics give the bare array the same likelihood under every permutation. Neither the amplitudes nor angular agreement alone can recover missing origin labels.

For four named directions use stereographic coordinates z = (n₁+i n₂)/(1−n₃) and compare

    C = (z₀−z₁)(z₂−z₃) / [(z₀−z₂)(z₁−z₃)].

The boost above sends z to (3z−1)/(3−z). The factors cancel from C, as for any common fractional linear map. On bearings 0,1,6,7 the two observers get −.8603796100. A reflection also passes. Bearings 0,1,6,8 give −.6937129434 + .8440825170i and distinguish it. Applying a 1% distortion z ↦ z + .01 conjugate(z) at the boosted frame changes the first ratio to −.8588765967 − .0181081545i. Rotating the added term by i gives −.8422992011 + .0014683103i. A proposed .01 minimum displacement fails for the same distortions at β=.9, where it falls below .0095. This finite calibration concerns directions, independently of the rounding of the currents.

## 2b · A different comparison across the source

Consider the conditional stationary, spherical vacuum exterior at area radii a=3/2 and b=5/2 in units L. Use the [same radial assumptions](equal_shells.md) as the Newton comparison. The leading radial and lapse perturbations agree with the family

    ds²/L² = −F dt² + dx²/F + x² dΩ²,      F=1−2q/x.

Here q′(0)=4κ per unit inner intervention t. Using the finite family at q=±.01 below tests the detector and the ray calculation only. The source derivation is first order. Its normalization, assignment of observers 291 and 288 to these stations and support in a common geometry are hypotheses. A homogeneous reference, held area radii and a transparent region are required.

**Instrument.** Near 291 launch a small, initially round pencil at sine of inclination 1/2. At far 288 compare separations on an orthonormal screen perpendicular to the central ray. The in-plane separation includes a projection cos β on arrival. Comparing arcs on the sphere directly would produce an apparent distortion even in flat space. Use H for log of the in-plane width divided by the transverse width, with equal launch angles in these two directions. Compare lengths, not squared widths or intensity.

Equivalently, put four identified emitters at equal proper offsets on the far screen, along the two axes in the order +,− in-plane then +,− transverse. With reciprocal propagation, the near observer sees the inverse map of the outgoing pencil. Use the same sign convention and transport the camera axes, with no parity reversal or focus. In the small-cross limit the angular locations, up to common scale, rotation and translation, are ±exp(−H) and ±i. Their ratio is

    C = 2/(1−i sinh H),       H = asinh(Im C / Re C).

Thus the test uses an image in **one** sky and does not require absolute magnification. It requires the four emitter locations to be calibrated independently as a round cross. They are additional measurements. Comparing arbitrary directions copied between observers would test something different. A smooth positive rescaling of Minkowski space preserves the null curves and angles. At the central ray it multiplies both transverse lengths by one factor. Its point-launched pencil has H=0, even when clock rates depend on position. This restricts use of a flat sky with a changed scale. It makes no general claim against conformal matter on a curved geometry.

### Derivation of the nonzero prediction

Write α for launch angle, β for arrival angle, Φ for the change of position angle and B for impact parameter. With a monotone outward ray and conserved frequency and angular momentum,

    B = a sin α / √F(a),    sin β = B√F(b)/b,
    Φ = ∫ₐᵇ B dx / [x² √(1−FB²/x²)].
    X = b cos β ∂αΦ,        Y = b sin Φ / sin α,     H=log(X/Y).

X measures a tilt dα. Y measures a rotation of the ray plane dψ with angular size sin α dψ. Varying arrival parameter adds only a tangent to the ray, which drops out on projection. Define the bend as Φ+β−α and z as received interval over emitted interval for stationary endpoints. Put u=cos α, v=√(1−a²sin²α/b²), Δ=1/a−1/b. At q=0 both widths equal bv−au. Differentiation at zero gives

    ∂q log z = Δ,         ∂q bend = 2(v−u)/(a sin α),
    ∂q H = 2Δ (v−u)/(v+u) = tan(Φ₀/2) ∂q bend.

For example, substituting y=a sin α/x in the first variation of Φ gives 2(v−u)/(a sin α)−Δ tan β₀. Differentiating this expression in α and using ∂αΦ₀=(bv−au)/(bv) in the width formula gives the third equality.

An independent check uses affine derivatives, with x′=√(1−FB²/x²) and Φ′=B/x² along the ray. Put U=xx′. Then U′=1−qB²/x³ and U″=kU for k=3qB²/x⁵. Differentiating at a fixed receiving radius gives X=(∂αB)U∫dλ/U² along the segment. Thus X″=kX. Differentiating Y gives Y″=−kY. Both start at zero with slope 1/√F(a). Before a focus, (X′Y−XY′)′=2kXY fixes the sign of H to that of q for nonradial rays. The independent integration checks both signs, the flat limit and two other inclinations.

| Slope per unit inner change | Prediction |
|---|---:|
| Log interval ratio | 1.06666667 κ |
| Bend in radians | .93774717 κ |
| Log width ratio | .10305114 κ |
| Imaginary part of the cross ratio | .20610229 κ |

The ratio of the last two physical effects H and bend is independent of q, as is the ratio of H to log z, .09661045. These comparisons test the geometry. They cannot determine the law's absolute gravitational strength by fitting the bend.

### Resolution and the shortest missing experiment

If four complex coordinates have errors bounded by ε and the shortest edge in the ratio has length at least d, set t=2ε/d<1. Each product changes fractionally by at most 2t+t² and the denominator retains at least (1−t)². Thus the relative error in C is at most (4t+2t²)/(1−t)². Add separate bounds for finite source size, orientation, material refraction and source shape. A centred four-arm cross cancels first-order relative finite-size terms for a smooth local map, by pairing the opposite points. A finite application needs a remainder bound or controlled refinement. The 1/256 current units give no angular error budget.

A sufficient next record is the image of the same calibrated cross for the source change, the [matched false source](../row_26/fourth_signal.md) and the reference, with a second angular size and a held orientation. Alternatively, derive the angular response on those same records from a calibrated metric and the light propagation theorem. The present sky supplies the angular coordinate comparison and no propagated image. A successful clock, angle and source correspondence would still need the proper regions and ordinary coupling for the complete Einstein argument.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_27
.venv/bin/python -B -m "$m.sky_shape"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_sky_shape"
~~~
