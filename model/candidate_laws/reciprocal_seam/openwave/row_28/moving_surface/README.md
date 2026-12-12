# Can two observers move the sphere without bending it?

**Two independent changes of centre can fix Λ without a horizon survey.** On a time-symmetric slice of a four-dimensional Einstein vacuum, a closed spherical surface has ΛA = 12π if it is totally geodesic and admits two independent infinitesimal normal motions preserving that property to first order. Two stations can establish independence. The bending condition is required across the surface. A clock crossing the cosmic age, a feed of global states and a measurement of acceleration are unnecessary for this implication.

On Level 202 the three local electric launches genuinely produce independent recorded changes. Testing those changes as displacements fails a separate requirement. **At 22 consecutive delays, no two independent mixtures have the required curvature response** on the tested wave operator. An independent orientation test rejects all three together on 23 delays even without assuming that operator. These are exclusions of two proposed measurement maps.

[Design](DESIGN.md) · [Geometric argument](PAIR.md) · [Scalar geometry in Lean](Pair.lean) · [Signals and tests](record.json) · [Instrument](read.py) · [Scalar reading tests in Lean](Readings.lean) · [Independent replay](test_surface.py)

## How much of the surface must observers measure?

* [Two clock rates](cap/README.md) can suffice on a static round cap. On the specified branch a ring enclosing a quarter of the total sphere area must run at half the pole rate. The Level 202 clocks agree within 0.1%. Their latitudes are unknown.
* [Three tours and the same beacons](cap/TOURS.md) remove the need to locate the receiver or assign common beacon rates on the static de Sitter branch. The minimum required mean inverse clock rate exceeds 1.124924. The measured upper bound is 1.000842.
* [Four stations](line/README.md) on a short geodesic can replace the area survey by one calibrated spacing once the two motions are qualified. The first usable electric comparison gives the flat limit. Nine later delays give mutually different apparent curvatures.
* [Three parallel area surveys](TRACE.md) can test the second derivative with a bounded remainder. The Level 2 field setting changes a parked reading through −12/5, 0, 12/5. All 187 electric differences stay fixed. A separate integrated trace formula quantifies the missing correction for the folded Level 202 triangles.
* [Allowing unknown positive edge weights](WEIGHTS.md) makes the local trace equations for the three signals feasible at delays 20 and 21. Both still fail the triangle orientation test. Those weights were selected using the readings.

## Which premise has changed?

If a surface is totally geodesic, initially parallel tangents show no bending relative to its normal. Have surveyors compare how that bending changes under two displacements. Measure all components of the spatial second fundamental form, including shear. An unchanged area alone is insufficient. On the [product vacuum control](../vacuum_source/README.md#constructed-controls-with-area-4π) **every** normal displacement preserves the intrinsic metric to first order. Only one independent normal displacement preserves the bending.

The [proof](PAIR.md) starts from the spatial [Einstein constraint](https://link.springer.com/article/10.1007/s41114-020-00030-z) and the variation of the second fundamental form. Each displacement f must obey Hess f = −M f with the same normal curvature tensor M. Two independent solutions imply the intrinsic Gaussian curvature K = Λ/3. The shape and vacuum assumptions are indispensable. The [time-symmetric, two-sided sphere and regularity assumptions](PAIR.md#what-observers-have-to-establish) apply throughout.

One could now use A = 20 × 4²⁰² P★ ℓP² if independently calibrated for this same survey, giving the [stated Level 202 value](../static_cap/README.md). The conclusion uses the integrated area. The observer comparisons below supply neither a proper area calibration nor two verified normal motions. They test the missing motion premise with actual signed responses. The level is fixed.

## Launch and calibration

Use the [three balanced turns](../redistribution/local/README.md) incident on observer 0 (1597151118). After returning the stock, compare with a parked copy. Independently use a unit normalized circulation on each of faces 1, 2 and 5. Participating rim owners sum their signed electric differences at each local comparison from release. Every reading is a simulated mean, aligned by comparison count under c3 on the larger [joined c2 chart](../light_area/README.md). No step count is converted to seconds. The earlier [three intact hexagons](../normal_plane/wave/README.md) use a different aperture.

Write G = CᵀC for the signed rim Gram matrix. Let Yₜ have one row per receiving face and one column per preparation. With face weights Aᵢ collected in a diagonal matrix B, the free step gives

    Y₋₁ = Y₀ = G[:,(1,2,5)],
    Yₜ₊₁ + Yₜ₋₁ = 2Yₜ − G B⁻¹ Yₜ / 9.

The replay uses integer arithmetic after clearing denominators. An independent first-order electric and magnetic step recovers all retained signed sums. Each of the first twelve groups of newly responding rims has rank three, starting with the launch rims themselves. On faces 1 and 2 the first two launches give rows (6,−1) and (−1,6) at release, determinant 35. This establishes independence of these signals.

Both mounted cuts of release `20261203-electric-seams-v1` reproduce the 3,768 surveyed port rows. The [receipt](record.json) binds both manifest digests and the port hash. The two origin faces 0 and 2 define depth zero. All launch faces have depth at most one. A path visiting an unknown face at depth 13 en route to a receiver of depth d takes at least 12 + (13−d) edges. Since Yₜ uses at most t+1 edges, retain only d+t ≤ 23. The result is the same for every completion of the surveyed chart with these rules.

## Test of any pair on the registered wave operator

Test displacements proportional to B⁻¹Yₜ times two fixed columns p and q of three launch coefficients. Assume that the measured spatial wave operator B⁻¹G represents the surface Laplacian up to a scalar per receiving site. This is stronger than the geometric theorem. The trace of the shape equation requires the operated pair to be proportional to the pair at each site. The unknown scalar may vary arbitrarily by site, covering both unknown local curvature and calibration.

At each site i let y be the three recorded sums at t and s their sum at t−1 and t+1. At release the backward record equals the initial one by the resting preparation. The recurrence and trace require

    (y × s) · (p × q) = 0.

Stack y × s from faces 0, 1 and 2. At release the determinant is −5010799/656100. All 22 determinants at t = 0 through 21 are nonzero. Hence p × q would vanish at every tested choice of delay. At t = 22 the next reading on face 1 exceeds the retained aperture. Two rows alone could not exclude every nonzero cross product by this rank test.

For a three-row matrix R let b = |det R|/(3 ‖adj R‖∞), using the maximum absolute row sum. Entry errors below b keep R invertible by the inverse norm bound. When each signed sum changes by at most ε, the error in a cross-product entry is at most ε(2‖y‖₁+‖s‖₁)+4ε². The calculation verifies the exclusion for ε = 10⁻⁵ throughout. This is a resolution requirement on the normalized sums. It supplies no statistical claim about a particular instrument.

**Combining early records cannot fix the problem on this operator.** Even a single displacement of the form B⁻¹ Σₜ Yₜ pₜ with arbitrary independent triples of coefficients through t = 10 fails the necessary trace equation unless every coefficient vanishes. Take its last nonzero coefficient pₖ. At a rim first responding at k+1 the proposed displacement is zero. The operated displacement there is −9 times the new response applied to pₖ, divided by the face weight. Three such rows have rank three. This contradicts the choice of pₖ. The [record](record.json) gives the exact rows, including very small arrivals. This exact argument does not inherit the preceding finite error allowance.

## Test without a wave speed or a Laplacian calibration

Suppose instead that the three launch signals yield three independent motions of the [proved kind](PAIR.md). That proof gives K = Λ/3 and M = K times the metric. On the resulting round sphere the three solutions are linear combinations of the three unit direction coordinates. This follows by matching value and gradient at one point and using uniqueness along curves. The normal signs must be compared consistently. Positive gains per receiver and a common invertible change of launch basis cannot change whether two determinants agree in sign.

Use the cyclic port order to test whether the face labels around two adjacent owners represent adjacent small geodesic triangles. Require the third vertices on opposite sides of the common great circle, and the common edge in opposite order. The two cyclic determinants must then have **the same sign**. This condition is directly falsifiable. At release, owners 1597150785 and 1597151106 yield

| Cyclic rim labels | Determinant of the three launch responses |
|---|---:|
| 1, 3, 0 | 1 |
| 1, 0, 5 | −40 |

Some adjacent pair fails at every delay 0 through 22, even allowing 0.001 per signed sum. The same six receiving rims (0, 1, 3, 5, 6, 9) suffice for all these tests. Of the 24 eligible adjacent pairs with four distinct labels and depth at most two, no set of five receiving rims witnesses a sign failure at every delay. The replay enumerates unions of the required rim sets with size at most five, starting with the delays having fewest choices. This minimum concerns that list and this sign test. It was selected after inspecting the signals. The sign test alone leaves open a pair of motions.

**Controls.** A pair of adjoining triangles on a round equator passes. Folding one across their edge reverses its sign. On a regular octahedral grid all three coordinate functions have the same graph eigenvalue, so all cross residuals vanish. Other responses, proper distance calibrations, extended preparations and mappings of the records to physical measurements remain possible. Neither test treats native triangles as a required spacetime geometry.

## Replay

From RER with the research environment, omit the mounted option for the portable replay.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/moving_surface
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.moving_surface.read --mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
python3 -B -m pytest -q -p no:cacheprovider "$d"
(cd Lean && lake env lean -DwarningAsError=true "../$d/Readings.lean" && lake env lean -DwarningAsError=true "../$d/Pair.lean")
~~~
