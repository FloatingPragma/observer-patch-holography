# One ray can predict mean free fall

**One outward light path through a surveyed band gives the same prediction as two clocks and an event count.** It uses where the ray passes and which direction it points. This avoids identifying each causal record with a unit of spacetime volume. Survey the radii independently. A change of the radius labels between observations can otherwise be invisible to every light measurement.

[Ray tracing](angular_release.py) · [Numerical results](angular_release.json) · [Independent checks](test_angular_release.py) · [Five finite identities in Lean](AngularRelease.lean) · [Alternative clock and count proof](release_count.md)

## A short proof

Use a common stationary spherical geometry on the band, with light following null geodesics and freely released bodies following timelike geodesics. In reference horizon units write

    ds² = −N² dT² + dx²/F + x² dΩ²,        N₀=√F₀=q(x)=√(1−x²).

Inner at areal radius u launches with fixed outward sine s>0. Follow the same type of ray in each preparation until it reaches radius v, without turning. Use a receiving array there. The landing point may move along that rim. At a crossing record the local angle θ from the outward radial direction and the azimuth Φ around the centre, in a shared plane. Put

    H = ∫ x³ cos θ dΦ,       z = δ log sin θᵥ,       k = δ log H.

Here δ compares the drive to the blank to first order. Conservation of frequency and angular momentum in this chart and projection on the local orthonormal frame give

    sin θ = us N(x)/(x N(u)),        dΦ/dx = tan θ/(x√F).

Thus sin θᵥ gives the [spacing comparison](interval_gain.md) up to the known factor us/v. Substitution gives H=(us/N(u))∫ᵤᵛ xN/√F dx. Its fractional change is exactly the [weighted count rate change](release_count.md) under the counting premises. For the optical route alone no count premise is needed. By the geodesic identity there, the mean inward change at release, averaged uniformly in areal radius, is

    Aᵤᵥ = [(1−v²) z + (v²−u²) k]/(v−u).

This is exact in the launch angle and first order in the source. The derivation makes no use of spherical vacuum field equations, the source energy or the expected radial falloff. The [formal checks](AngularRelease.lean) verify the finite algebra including error propagation. Independent inputs include the station radii, radial axes and a common calibration of paths and free probes.

## A direct protocol for the two rows

1. Keep the [incoming signal](incoming.md) for the energy. Hold the station survey fixed independently of its intensity. Use the [two separate bands](release_count.md#double-both-radii) and the same source and reference in both. Identify stationary observers by their records, including which fronts and apertures match between trials.
2. Send a tagged ray at s=1/2, and repeat at s=1/3 as a control. Each choice is one path family, with repeated preparations for sampling. Integrate the recorded crossings. For example, if the azimuth spans P, sample a uniformly chosen azimuth in that interval and multiply the mean of x³ cos θ by P. This needs independently located relays or a validated interpolation. The same ray need not survive an intermediate detector. Use identical copies and keep missed trials.
3. For OW-26 compare the two mean releases and their **absolute** strength with the [independent calibration](shell_scale.md). If the response is −E/(4ηx²), then 4ηuv Aᵤᵥ=E. For OW-27 hold out the second launch, repeat at a known spacing and predict both the angle at the actual receiver and its proper arrival spacing. A test at the same two fixed stations instead requires [adjusting the launch](../row_27/pulse_window.md). Neither procedure can use the held reading to set the geometry.

## Ray tracing with an independent force calculation

The calculation integrates null Hamilton equations, using azimuth as parameter. It evaluates H on the ray and compares with the direct initial acceleration −F ∂ₓ log N. Both blank flights at s=1/2 fit between −.08 and .07 in the reference chart. The table gives first variations per unit μ for N²=F=1−x²−2μ/x. This prescribed exterior is a test of the inference.

| Band | Blank flight | z | k | Inferred mean inward change |
|---|---:|---:|---:|---:|
| .20 to .25 | .058840 | .941667 | 5.208333 | 20 |
| .40 to .50 | .139650 | .309524 | 2.976190 | 5 |

The second angle returns the same means. A different metric with δ log N=.12+sin(9x) and δ log √F=.7 cos(6x) gives −3.77669 and −3.74528. A constant time rescaling or an unchanged metric gives zero. The detector can therefore return an outward response and does not impose the inverse square.

**Endpoint control.** Multiply the blank metric by exp(2t h(x)), with h=sin⁴(π(x−u)/(v−u)) between the rims and zero outside. The same path, angular sweep, incidence angles and elapsed times at the ends survive. Yet the new areal radius along the ray is x exp(t h). It stays increasing for small |t|. Consequently k=3∫x h dx/∫x dx=9/8 while z=0. The mean changes by 9(u+v)/8. Any finite list of stations permits bumps in its unsampled gaps. A second endpoint angle cannot replace coverage.

**Accuracy.** For w=x³ cos θ and n equally spaced azimuth bins, exact midpoint samples give error at most P³ sup|w″|/(24n²) in H. For blank rays put b=us/q(u), y=tan[Φ+acos(b/(u√(1+b²)))]. Then w=b³y(1+y²)/(1+b²). The checked relative error at 64 bins is below .000008 on both bands and both launches. The driven profile requires its own bound. Sampling error, angular resolution and station placement also enter. A relative error at most e<1 per H costs at most 2 atanh e in a log ratio before dividing by a drive increment. No precision on the actual v4 measurements is inferred.

**Standing.** The common geometric readout is conditional. On v4 the [same pulse at two receivers](../row_27/shared_light.md) is evidence on field comparisons. The [nine-holder control](nine_markers.md) shows why using uncalibrated contact durations and trigger counts can imitate the desired ratio. The [angular pulse comparison](../row_27/angular_pulse.md) on a supplied chart cannot supply an independent radius survey. Establishing the changed optical track on the same source would be new evidence. This calculation reports no measured pull.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.angular_release` and the linked tests from the repository root.
