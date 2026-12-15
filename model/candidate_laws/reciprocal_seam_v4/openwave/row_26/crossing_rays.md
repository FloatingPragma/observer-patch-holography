# A tangential light ray predicts initial free fall

**One grazing turn suffices locally even if the spherical geometry changes during flight.** A second method uses two ordinary rays crossing at different inclinations. A single oblique direction can give a perfect inverse square when the true extra pull is zero.

[Ray calculation](crossing_rays.py) · [Synthetic readings](crossing_rays.json) · [Checks](test_crossing_rays.py) · [Stationary band average](angular_release.md)

## 2b · What Inner and Outer would record

At a chosen event Inner launches a tangent ray. Neighbouring relays report the areal radius x, azimuth Φ around the centre and incidence θ relative to the outward radial direction. All are at fixed radii, independently surveyed by circumference. Choose the plane and its positive azimuth along the ray. On matched repeats identify the same event from the local clocks and source record, including misses. For a symmetric measurement use a passing ray tangent there with samples before and after the turn. Outer repeats at twice the radius.

Use a common smooth spherical metric in an untrapped region,

    ds² = −N(T,x)² dT² + dx²/F(T,x) + x²dΩ²,    N,F > 0.

Assume light and free probes follow its null and timelike geodesics. Let a be the initial second derivative of x on the proper clock of a body released at rest there. The radial geodesic equation gives a=−F ∂ₓlog N. Write D_full=−x²a. At the turn set B=d²x/dΦ² and L=dθ/dΦ. For a simple turn the prediction is

    D_full = B²/(x L²) − B.

Indeed dx/dΦ=x√F cot θ by local direction measurement. At θ=π/2 its derivative gives B=−x√F L. For the light ray at this event dx/dλ=0 in affine parameter λ, so N dT/dλ=x dΦ/dλ. The two surviving radial Christoffel terms Γˣ_TT=F N ∂ₓN and Γˣ_ΦΦ=−Fx give B=xF−D_full. All time derivatives drop out. A circular orbit or degenerate turn with L=0 cannot supply this ratio.

**Test the strength separately.** D weighs the [same compact pulse](incoming.md) by independent field records. Measure the drive derivative δD_full at fixed radius and matched epoch, subtracting the blank expansion. The [boundary calibration](shell_scale.md) would predict δD_full=E/(4η) in common units if its geometric transfer holds. Neither the energy nor that strength is an input to the angular inference. Equality at doubled radii predicts a fourfold weakening of acceleration there. Extending to all radii needs coverage or a further theorem. The [one curvature sign](one_ricci.md) extension assumes stationarity and matching band averages.

## Independent check with two oblique rays

At the same event use distinct signed radial cosines cᵢ=cos θᵢ with 0<|cᵢ|<1. Differentiate along each path with respect to **increasing x**, even for incoming light. Put gᵢ=dₓ log(x sin θᵢ). With local frequency ω, the conserved angular momentum is xω sin θ. The time geodesic equation gives

    d(−Nω)/dλ = −ω² [∂_T log N + cᵢ² ∂_T log √F],    dx/dλ=ω√F cᵢ,
    gᵢ = ∂ₓ log N − cᵢ (∂_T log √F)/(N√F).

The radial term has cᵢ² before dividing by dx/dλ. Thus the slope in cᵢ measures a time change and the intercept gives the required gradient. Use the first azimuth track for scale,

    D_full = (tan θ₁ / Φ₁′)² (c₁ g₂−c₂ g₁)/(c₁−c₂).

Opposite cosines give equal weights. Nearly equal cosines amplify errors. A third direction tests the affine prediction. In a stationary chart either ray suffices. This local inference needs neither a clock zero shared across stations nor calibration of event density. The common geometry, areal survey, direction frames and matching of crossings remain essential. The [conformal control](angular_release.md#ray-tracing-with-an-independent-force-calculation) explains why endpoint observations alone fail.

**False positive.** Take q²=1−x², N=q and F=q² exp[−2tT/(c₁x²)], where t is the drive and T=0 the comparison. Then D_full=−x³ for every t there. Using the first ray alone as if stationary gives D_full+t at every x. This is exactly the spurious unit inward response. An added genuine mass term, replacing q² by q²−2t/x in both factors, makes that one-ray estimate double the true change.

## Coverage and precision

The [checks](test_crossing_rays.py) integrate the affine equations through x=.20, .25, .40 and .50. At each blank turn of radius x the track is x sec Φ and the clock offset is atanh(x tan Φ/q). Samples at Φ=±.001 and the two-ray samples at radial offsets ±.0001 all fit |T|<.001 in the blank. The [compact source](../row_27/pulse_window.md) vanishes throughout these neighbourhoods for either width. This checks the reference schedule. Driven trials need the same coverage. Do not compare turns that drift to different radii.

With drive ±.001 and five prescribed geometries the largest absolute discrepancies from the direct timelike difference quotient are below .0000022 for grazing and .000003 for the crossing pair. The cosines are .6 and −.8. The held .8 slope differs from prediction by less than .00000002. The [wave profile](angular_release.py) gives negative responses and a pure clock relabelling gives zero. These are numerical controls.

At a tangent emission, a single later sample a small azimuth h away gives B≈2Δx/h² and L≈Δθ/h with errors of order h. At x=.2 on the two changing radial controls the error in the inferred drive slope drops from about .00118 to .000118 on reducing h from .001 to .0001. Symmetric samples along a passing ray instead give the usual second and first differences. For exact azimuth marks, absolute per-reading errors eₓ,eθ and smooth tracks, their errors are bounded by

    |ΔB| ≤ 4eₓ/h² + h² sup|x⁽⁴⁾|/12,    |ΔL| ≤ eθ/h + h² sup|θ⁽³⁾|/6.

Propagate the resulting intervals through the formula only if x and |L| are bounded away from zero. Include targeting, epoch, angular calibration and drive errors separately. The radial excursions at the first turn are only about 10⁻⁷ horizon units. V4 has yet to supply this geometry and resolution on the same pulse. No attraction is measured here.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.crossing_rays` from the repository root.
