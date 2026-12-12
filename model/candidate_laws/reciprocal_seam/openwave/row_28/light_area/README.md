# Measuring an optical area from 24 local electric returns

The [directional comparison](../record_ball/recovery/screen/ruler/README.md) lets the overall scale vary freely. On the 412-reporter window the two area numbers nearly coincide while the shapes disagree.

[One charge transfer](collective/README.md) now determines every measured coefficient on this aperture. A [separate estimate from broad electric variations](collective/AREA.md) tests a common Maxwell description and its dependence on the window.

**Observer 0 and a neighbour each obtain a local estimate of how many low-frequency waves the screen can carry.** Their readings at filter width 32 give **1.74379 and 1.76055** square light ticks per owner. This estimate uses no sphere radius, fundamental frequency, cosmological measurement or shape fit. The answer changes with filter width. Its large-scale limit and conversion into Planck areas remain open.

[Two windows](PAIRED.md) · [Action comparison](../action_area/FACES.md) · [Design](DESIGN.md) · [Surveyed ports](ports.json) · [Exact readings and release digests](record.json) · [Replay](read.py) · [Precision certificate](precision.py) · [Checks](test_light.py)

## Two ways to predict the same record

Use the [balanced winding preparation](../central_capacity/README.md) on the two hexagons of the [earlier survey](../quantum_words/README.md). Observer 1597151106 reads face 0 and observer 0 (1597151118) reads face 2. On separate appointments complete one turn, restore the stocks, then release the field. Compare with a parked copy and divide by the magnitude of the −3 write. The six rim readers sum oriented outward electric differences at launch and at each of 23 further comparisons. They pool records afterwards. The table uses the declared [c2 chart and c3 calendar](../../../SPEC.md#declared-construction). The turns, copies, evolution and measurements are simulated follow-ups.

A second calculation uses only the surveyed corners. Stay with probability 1/2. Otherwise draw one corner of the current face uniformly. At that owner pick one of the three corners uniformly and report its face. Count the fraction of weighted choice sequences that return to the first face. These are enumerated choices on the supplied port records. They require no travelling neutral particle or shared clock. Nine isolated owners contribute archived corners to the chart. Their private reports cannot reach the centre on enrolled links. The electric receiver needs none of those entries as inputs.

All **48 signed sums** are predicted by the corner calculation. Weight distinct owners equally in the first draw and the two-step returns change from 373/810 to 1489/3240 on face 0 and from 4429/9720 to 2587/5670 on face 2. Sampling four electric readings starting at launch, the corner predictions distinguish gaps of one, two and three updates among constant gaps one through seven. Each site recovers a squared step of **1/9** at unit cadence. This calibrates the step against the corner convention. Elapsed proper time in seconds is separate.

## Exact identity

Write A for diagonal face weights, T for the count of each owner’s corners on each face and C for oriented seam-by-face incidence. By the [finite corner identity](../../../../../../Lean/Screen/AreaWeightedFaceStep.lean#L191), the draw without the stay option and the draw with it have matrices

    P = A⁻¹ TᵀT / 18 = I − A⁻¹ CᵀC / 9,       R = (I + P) / 2.

The T formula counts a first draw out of 6Aᵢ choices and a second out of three. Both operators are self-adjoint in the A inner product. The spectrum of R is in [1/2,1]. Write rₙ = (Rⁿ)ᵢᵢ. For step h = 1/3, zero initial magnetic difference and electric launch Cᵢ, the successive readings are

    p₋₁(x) = p₀(x) = 1,       pₜ₊₁(x) = 2x pₜ(x) − pₜ₋₁(x),
    yₜ = 18 Aᵢ [(I−R) pₜ(R)]ᵢᵢ.

The staggered field recurrence on the launch is the same recurrence at I − CCᵀ/18. Moving C to the left converts it to R. For arbitrary step h the first change is y₀−y₁ = 324 h² Aᵢ (1−2r₁+r₂), giving the step check.

Define a finite optical area statistic by

    aᵢ(m) = 2πm (rₘ − r₂ₘ) / Aᵢ
          = (πm/9) Σₙ₌ₘ…₂ₘ₋₁ Σₜ₌₀…ₙ 2⁻ⁿ binom(n,⌊(n−t)/2⌋) yₜ.

Multiplying pₜ by x averages its two neighbours, reflecting at t = 0. After n multiplications the ordinary ±1 walk folds negative indices by j ↦ −1−j. The binomial coefficients above are the resulting weights. They sum to one at fixed n. Applying the identity to rₙ−rₙ₊₁ and summing proves the formula. The transformation is triangular with nonzero diagonal, so the corner probabilities also predict each signed return. The constant mode cancels. With all 2m readings and absolute error ε on each sum, the area error is at most πm²ε/9.

## What the finite records determine

The radius-3,000 and radius-7,904 cuts of release `20261203-electric-seams-v1` agree on 3,768 port rows. The expanded [survey](../quantum_words/survey.py) closes 1,059 joined faces to depth 12. An inverse walk independently counts each corner. All interior draw probabilities sum to one. A walk leaving the patch and returning needs at least 26 transitions. Thus all moments through degree 24 and all 24 electric sums are exact for every completion preserving the surveyed slots, rotations and c2 enrolment.

For longer windows expand xⁿ in Chebyshev polynomials of 4x−3. With 4x−3 = cos θ and z = exp(iθ), the coefficients are the folded Laurent coefficients of ((6+z+z⁻¹)/8)ⁿ. Use the first 25 measured moments and bound each higher polynomial by one. The sum of absolute omitted coefficients in the difference gives a rigorous remainder on every completion.

| m | Face 0 | Face 2 | Regular calibration |
| ---: | ---: | ---: | ---: |
| 1 | 1.295422 | 1.325804 | 1.279908 |
| 2 | 2.703082 | 2.809497 | 2.635232 |
| 4 | 3.596455 | 3.628699 | 3.460505 |
| 8 | 3.124127 | 2.640291 | 3.103953 |
| 16 | 2.270047 | 1.801820 | 2.766510 |
| 32 | 1.7605493–1.7605500 | 1.7437871–1.7437879 | 2.668084 |
| 64 | 1.78679–1.79959 | 1.77630–1.78910 | 2.630614 |

Single entries are rounded. With exact input, each interval at 64 lies above its counterpart at 32.

**Limited precision.** The moment transformation can strongly amplify rounding. For m = 32 a second filter uses the 24 rim sums directly. Each face has Aᵢ = 1. The [certificate](precision.py) checks on the entire interval [1/2,1] that

    |64(x³²−x⁶⁴) − Σₜ wₜ 18(1−x)pₜ(x)| ≤ 1/400.

The weights were selected afterwards by linear minimax approximation on 1,025 equally spaced spectral points with a penalty of 10⁻⁶ times the sum of absolute weights. They use no archive readings. The proof converts the residual to Bernstein coefficients and bisects until every coefficient obeys the bound, using exact integers on seven subintervals. A Bernstein polynomial is a convex combination of its coefficients. Averaging over the unit local spectral measure preserves the bound. For returns rounded to a millionth with allowed absolute error 10⁻⁶ each, add 10⁻⁶ Σ|wₜ| and multiply by π. This gives **1.74972–1.77011** and **1.73307–1.75346**. These are detector requirements. No such physical precision is asserted for the sphere.

## Independent optical normalization

Take a connected two-dimensional periodic continuation with a finite cell, N owners per period and W = Σ Aᵢ = N/2. Use period coordinates, so one cell has coordinate area one. Suppose the lowest wave phase per comparison has squared dispersion ξᵀDξ + o(|ξ|²) with D positive definite. The optical area of the cell in squared light ticks is then 1/√det D. The [angular measurement](../../row_26/operational_coarea/rotating_rim/return_area/SPEED.md) derives this dispersion from the energy minimum for a periodic join.

The Fourier matrix R(ξ) has top eigenvalue cos of that phase. Equality to one requires zero differences along all edges. Connectivity forces a constant and trivial period phases. At zero it is simple, with diagonal projector weight Aᵢ/W. Contributions away from that branch near zero are exponentially small. Rescaling ξ by 1/√m in the Fourier integral, the positive quadratic lower bound on 1−cos gives Gaussian domination. Therefore

    rₘ ∼ Aᵢ / (2πm W √det D),       lim aᵢ(m) = 1 / (N √det D).

This is the optical area per owner from propagation, including anisotropic dispersion. On the regular triangular plane the [independent phase comparison](../../row_29/README.md#how-close-is-the-screen-field-to-a-transverse-wave) gives D = [[2,−1],[−1,2]]/9, N = 2. Its optical area is 3√3/2 = 2.598076. For the regular column a pair of independent choices among three steps returns after k pairs in Σⱼ binom(k,j)² binom(2j,j) of 9ᵏ words, by matching the two triples of occupation counts. Mix k with the binomial stay rule. At 64 the reference still differs from its limit by 1.25%.

**Scope for OW-28.** The normalization proof uses a periodic plane. On a fixed finite connected sphere the constant mode cancels and the statistic eventually goes to zero. Transferring the optical scale requires a controlled intermediate range on the actual enrolment, a physical clock and identification of the measured area with the relevant observer surface. The registered Level 202 cut supplies the finite readings. It supplies no periodic continuation, Planck calibration or vacuum horizon identity.

## Replay

From RER, use the research environment. The mounted option rechecks both manifest digests, geometry, array lengths and the selected rows.

~~~sh
d=model/candidate_laws/reciprocal_seam/openwave/row_28/light_area
m=model.candidate_laws.reciprocal_seam.openwave.row_28.light_area.read
(cd "$d" && shasum -a 256 -c SHA256SUMS)
python3 -B -m "$m"
python3 -B -m pytest -q -p no:cacheprovider "$d"
python3 -B -m "$m" --mounted "/Volumes/My Passport/OPH Universes/Reciprocal Seam/20261203-electric-seams-v1/observations"
~~~
