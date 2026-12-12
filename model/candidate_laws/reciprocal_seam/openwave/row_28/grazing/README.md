# Can a single light ray establish the vacuum geometry?

**Yes, under the focusing and calibration hypotheses below.** A ray from its closest approach to an outer receiver determines a sharp comparison. Saturation forces a constant-curvature interior. One additional angle gives the curvature in local radius units. One timed radial return sets the absolute scale. No prior value of Λ or physical area per pixel enters this inference.

**The electric readings tested here do not pass.** On the Level 202 aperture, two different right triangles with the same endpoints imply clock ratios 588/2537 and 243/344. Neither agrees with the separately timed pulses. This tests the direction and clock interpretation. It leaves the physical curvature open.

[Design](DESIGN.md) · [Measurements](record.json) · [Program](measure.py) · [Scalar proof](Grazing.lean) · [Tests](test_grazing.py)

## Use only a central opening, an incidence and a return

Use the [regular static spherical description and both null convergence signs](../vacuum_identity/README.md) on a ball through the outer station. Name the central observer O and two supported stations A and B. Survey their areal radius ratio u = a/b, 0 < u < 1, independently of the direction data. No absolute length is needed yet. Compare these three bearings on an unobstructed light path.

* At A the ray to B leaves perpendicular to the direction of O. A is a regular turning point. Radius increases strictly to B.
* O records the opening φ between A and B. Use the actual swept angle on the direct path, with no winding or ambiguity of images.
* At B the directions of A and O are separated by β.

The necessary inequality is **φ ≥ acos u**. At equality the entire interior out to B has constant curvature. In particular, if φ and β are acute and sum to less than 90°, the effective constant is positive. The independently measured ratio matters. Setting u equal to cos φ would put the critical test into the calibration.

### Why equality suffices

In the [shell notation](../vacuum_identity/README.md#boundary-identity) write g = q/U. Here q is the stationary lapse normalised at O, and U is the derivative of areal radius with respect to radial proper distance. The focusing signs imply g is nondecreasing outwards, D ≥ 0 and r g D is nondecreasing from zero. Write x = a/r and evaluate functions at r = a/x. The boundary identity gives

    d(x²q²)/dx = 2x g²(1−D).
    F(x) = g²(1−x²) − [q(a)² − x²q²],
    F′(x) = (1−x²)(g²)′ − 2xg²D ≤ 0,    F(1) = 0.

Thus F ≥ 0. On a static null ray the angular momentum divided by the conserved energy is a/q(a) at the turn. Substitution into the null line element yields

    φ = ∫ᵤ¹ g dx / √[q(a)²−x²q²] ≥ ∫ᵤ¹ dx / √(1−x²) = acos u.

The positive denominator in the interior and the integrable turning limit are part of the path hypothesis. Equality of integrals forces pointwise equality on the open interval by continuity. Hence F vanishes, and D vanishes too. The [Lean check](Grazing.lean) verifies the derivative algebra and the sign and dense-zero inferences from mean-value secants. Continuity extends the zero to B. Monotonicity of r g D then gives zero all the way to O, so both null contractions vanish and q² = U² = 1 − k r² for constant k. This is a result on that ball. Calling 3k the cosmological constant requires the effective vacuum reference, including the separation of other sources. A continuation beyond B requires its own justification.

For an outward launch at angle α short of a right angle, the squared denominator acquires q(a)² cot²α. Since g ≥ 1, the same proof gives φ ≥ θ − asin(u sin θ), θ = atan(tan α/q(a)). As α tends to zero the angular diameter distance from A to B is b times the limit of φ/α, at least (b−a)/q(a). The [two endpoint angles](../paired_angles/README.md) give another comparison without a grazing launch.

### Scale and falsification

Let s = u² and e = sin²β. Conservation at B gives e = s q(b)²/q(a)². Therefore at equality,

    k a² = (s−e)/(1−e),    q(b) = tan φ tan β,    Λeff = 3k.

A positive-curvature radial echo to the centre takes half the prompt round-trip duration times c equal to L = q(b) atanh(b√k)/√k on B’s proper clock. Since atanh(b√k) = acosh(1/q(b)), the absolute prediction is

    Λeff = 3 [q(b) acosh(1/q(b)) / L]².

Alternatively a surveyed proper area S at A gives Λeff S = 12π(s−e)/(1−e). This supplies a direct check of the [screen amplitude](../static_cap/README.md). If A represents a patch of chart weight p and S has the proposed conversion, the [loop response](../operational_endpoint/README.md) predicts (1−s)/(1−e) = J/p. A failed comparison after calibration falsifies the joint identification. An unresolved angular excess alone cannot establish exact equality.

**Control.** With radii 1 and 2 and q² = U² = 1 − k r² + h r⁴ the two null readings are 0 and 5h r². The integral gives cos² φ = (1/4−h)/(1−h). The flat and k = 1/9 vacuum cases both saturate at h = 0. Their sin²β values are 1/4 and 5/32, distinguishing them. The synthetic radial echo recovers k = 1/9. At h = 0.01 the opening increases by over 0.008 radians and fails saturation. The sign conditions alone do not enforce the result.

## Which stations agree on Level 202?

Use the [signed launches and six-sector detector](../sky_angles/README.md) on the two-cut aperture of release `20261203-electric-seams-v1`, with the same [manifest and engine digests](record.json). These are commissioned follow-ups, not archived sky observations. Face labels identify groups of boundary owners. Among 34,220 triples of the 60 hexagons, 2,652 have all six protected first moments. Of 503 right corners, 86 have two acute remaining angles, 16 of those give the flat sum and 15 have a deficit. The aperture gives no independent areal ratio, so instead test a **necessary consequence** of the proposed identification. Each deficit triangle predicts a stationary ratio for its opposite endpoints even without an absolute area. Swapping the centre and the outer endpoint preserves the inferred ratio of the slower to the faster clock.

| O, B | Turning face A | Required q(b) |
| --- | --- | --- |
| 0, 35 | 12 | 2/9 |
| 0, 35 | 36 | 20/27 |
| 1, 37 | 27 | 588/2537 |
| 1, 37 | 31 | 243/344 |

Face 1 includes observer 0, owner 1597151118. Face 0 is a loop label. The two discrepancies each concern a single pair. No choice of time units makes that pair have both ratios. For all 15 predictions the largest q(b) is 6/7. A cyclic change of sector origin leaves every dot product and signed opening unchanged. Reversing a launch requires correcting the known polarity. The [independent angle reconstruction](test_grazing.py) sums the six side vectors. Every retained nonzero side exceeds 0.00006 and every moment norm exceeds 0.001 in unit launch divisions. With absolute side errors ≤10⁻⁹ and a 10⁻⁸ trigger, each opening has error ≤2 asin(6 × 10⁻⁶). The hyperbolic angle law gives q(b) = sin φ sin β / (cos α + cos φ cos β), including a small error in the right angle. Every upper bound remains below 0.858. This checks the selected triangles at finite resolution. It makes no completeness claim for additional near-right corners in noisy data.

**Separate clock reading.** For the 13 distinct endpoint pairs, compare launches spaced by eight appointments with their receptions. A delayed copy on the same stationary field step shifts the entire difference trace by the same eight steps. Matched blank copies remove earlier launches. On one enrolled seam per station measure the [equal-charge exchange hand](../../row_27/charged_wave_ranging/clock_reader.py) with exposure (5−√5)π/12 radians per appointment. Both quadratures at nine positions use fresh copies and 2²² binary trials each. A simultaneous 99% Hoeffding interval covers all 504 quadratures including a slower control. All duration-ratio intervals lie within 0.997416–1.002462. Driving the remote hand at 6/7 duty gives 0.854984–0.859238. The control resolves the difference. The experiment supplies equal exposure per appointment on the two arms. The physical qualification of those hands and the direct-ray reading are precisely what is being tested.

From the repository root run

~~~sh
p=model/candidate_laws/reciprocal_seam/openwave/row_28/grazing
python -m pytest -q "$p"
python -m model.candidate_laws.reciprocal_seam.openwave.row_28.grazing.measure
(cd Lean && lake env lean -j1 -DwarningAsError=true "../$p/Grazing.lean")
~~~
