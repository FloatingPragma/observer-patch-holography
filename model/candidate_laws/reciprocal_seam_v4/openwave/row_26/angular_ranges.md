# Ten short lengths on the angular response

**C and D's pooled signs give a local angular scalar that rises with the GH odd rate on one launch family and falls on another.** Both families agree on all reference angles. The [analytic comparison](angular_form.py) uses the local shape. Here the [tetrahedral estimator](tetra_ranges.md) uses ten short lengths and no scalar as input.

[Calculation](angular_ranges.py) · [Numerical survey](angular_ranges.json) · [Tests](test_angular_ranges.py)

## 2a · What is compared

Use the [CD exchange contrasts](exchange_form.json) at cut 12 on the [nine-holder registration](rim_shift.md), manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. This reprocesses simulated colour readings on the supplied schedule. Keep the [pilot launch settings](spot_metric.py) L fixed while changing the GH odd probability p. The real overlap of two launches follows by polarization from the quadratic response to the launches and their sum, retaining their calibrated norms. Write

    K = K₀ + p K₁,    B = Re(L* K Lᵀ) = C Cᵀ,
    v(x) = (1,x₁,x₂,x₃,|x|²),    Y(x) = v(x) C / |v(x) C|.

Here * is entrywise conjugation. Inner products of Y are normalized signed overlaps. For the control replace L by L times the transpose of the reflection in [the analytic test](angular_form.py). This preserves B at p=1/3. These are different preparations.

## 2b · Which distance enters

Use the metric induced on this three-dimensional family by unit-vector angles. With tangent rows J and g=JJᵀ at the pilot centre, send the four unit tetrahedral rows U to offsets ρ U chol(g)⁻¹ and repeat with −ρ. The radius is a tangent scale recalibrated for each p. The four perturbed launches need only be regular to leading order.

For each of the ten pairs let Δ=Y₂−Y₁, d²=Δ·Δ. At either endpoint form nᵢ², the squared norm of Δ after removing its projection into that endpoint's tangent space. The three squared-length tables use

* the chord d²,
* the ambient great-circle angle squared, (2 arcsin(d/2))²,
* the intrinsic approximation d²+(n₁²+n₂²)/6.

For a smooth unit-speed geodesic of length ℓ on the image, its midpoint acceleration b is normal. Differentiating unit speed twice gives velocity dotted with the third derivative equal to −|b|². Expanding the chord about the midpoint gives d²=ℓ²−ℓ⁴|b|²/12+O(ℓ⁶). Each endpoint normal displacement starts with ℓ²b/2. In the sum of their squared norms the odd terms cancel by reversal. The third table therefore agrees through fifth order. This requires a regular local image and a short geodesic on it. A great circle can leave the image.

## Numerical controls

Average the two orientations after applying the Schur correction in [the range test](tetra_ranges.py). This cancels the odd terms in the smooth expansion. For the table take four times the mean at .00125 minus the mean at .0025, divided by three. This cancels the quadratic error.

| GH odd p | Chord | Ambient arc | Intrinsic | Intrinsic, reflected launch |
|---|---:|---:|---:|---:|
| 1/6 | 13.78515 | 6.28515 | 6.05786345 | 6.0840814 |
| 1/3 | 13.85490 | 6.35490 | 6.06935085 | 6.0693509 |
| 1/2 | 13.96357 | 6.46357 | 6.08613567 | 6.0549468 |

The original intrinsic estimates agree with the analytic values within 4×10⁻⁸ on this run. Rotating the tetrahedron gives agreement within 10⁻⁷. The two ambient controls remain biased as the radius shrinks. Even with the intrinsic correction the single-radius orientation means at .02 are 6.01606, 6.01586, 6.01402 in order, reversing the limiting trend.

**Resolution matters.** At radii .005 and .01 the original combined estimates already agree within .00001. If each final squared length has absolute error at most 10⁻¹⁴, the [positive-weight bound](range_precision.md) gives an additional combined scalar error at most .001609, sufficient to separate them. At .00125 and .0025 that bound reaches .41184. This conditional estimate covers the final table only. Neither the observed convergence nor that bound certifies the expansion remainder, uncertainties in the initial signs or physical clock calibration.

The angles describe the chosen response family. An independent comparison still has to identify spatial geodesic lengths on the same rest section before this scalar can predict proper area at fixed volume or a gravitational reading.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.angular_ranges"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_angular_ranges"
~~~
