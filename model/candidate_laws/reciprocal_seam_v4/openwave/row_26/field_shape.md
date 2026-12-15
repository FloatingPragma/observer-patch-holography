# A field comparison that could choose the ruler

**The two proposed geometries give opposite predictions for two scalar correlations.** The difference is measurable in the prepared continuum comparison. The present six-holder field interface cannot yet deliver those two readings at the distinct locations.

[Forecasts and access check](field_shape.json) · [Calculation](field_shape.py) · [Tests](test_field_shape.py) · [Changing shape](shape_clock.md) · [Existing field instrument](word_ranges.md)

## What the surface construction contributes

The current construction paper's scalar comparison starts with the vacuum-subtracted square and fourth power of a scalar on a regular 2+1 dimensional patch. At frequency E and planar momentum k put q²=E²−|k|²>0. The respective normalized spectra are 1/q and q, with vanishing cross term. Combining the two readings A and B as cos(qz)A+sin(qz)B/q cancels the reflected image at the sum of the two depths. With both channels one obtains the massless 3+1 dimensional two-point function. The boundary mode interpretation has a precedent in [Behan et al.](https://arxiv.org/abs/2009.03336).

This supplies a proposed instrument. With common exponential frequency resolution, unit self-response and c=1, its normalized cross reading is

    C = 1 / [(1+iτ)² + D].

Here τ is the signed lag and D the squared separation, in the resolution units. The inverse response has imaginary part 2τ. Hence D=Re(1/C)−1+τ². Use separately calibrated clocks and filters. A common rescaling of distances and resolution cannot be decided by this dimensionless reading alone. The construction's single-patch triple derivative 6√(3/N) at N=1 also shows why its two-point reading alone cannot establish the full translation-invariant field. The higher-moment limit uses many separated patches.

## Two ranges and a third held out

Take 0, 1, 4 to mean 288, 291, 483 in the [012 comparison](dual_face.md). Normalize the cross-distance to one resolution unit at the isotropic reference. Use one common reference across preparations. Let T be the squared transverse length factor and L the squared axial one. Then

    D₀₁=T,       D₀₄=(T+2L)/3,       D₁₄=D₀₁+D₀₄.

The first two comparisons recover T and L. The third tests the assignments independently. The relative volume is T√L, so a new transfer does not need to assume constant volume. The direct chart gives T=h, L=h⁻² and the dual gives T=1/h, L=h² for the particular calibrated transfer.

| Setting h=128/127 | C₀₁ | C₀₄ | Held C₁₄ |
|---|---:|---:|---:|
| Direct | .498039 | .501945 | .333320 |
| Dual | .501961 | .498024 | .333320 |

At a matched stop, absolute errors below .0019 per normalized correlation suffice to resolve the sign for these predictions. The reference setting gives .5, .5 and 1/3. Using only the even channel gives .4375 on 01 there. In the separate planar quadrature cross-check the largest complex error on the three pairs at all settings was below .000022. This is numerical agreement for declared filters. The geometry enters that test as the chosen probe separation. Only an independent delivery on identified records could select a row of the table.

**Two clock bins if the gain is unknown.** Permit different constant positive real gains on each pair and a fixed unknown lag. Write X+iY for the reciprocal measured correlation. Then X=a(1+D)−Y²/(4a), with a the reciprocal gain. Delay the first participant once by exactly one local resolution width. If X₂−X₁ is resolved and nonzero, a=(Y₁²−Y₂²)/[4(X₂−X₁)]. The lag step Δ=(Y₂−Y₁)/(2a) equals 2ℓᵢ/(ℓᵢ+ℓⱼ) for local widths ℓᵢ and ℓⱼ under the specified exponential filters. The recovered D divided by Δ² is the squared range in the first participant's units. Infer ℓⱼ/ℓᵢ=2/Δ−1. Compare 01 and 04 on 0's unit and convert 14 by the measured width ratio. The ratios must compose around the triangle. Symmetric opposite lags can make this inversion singular. Drift, uncalibrated complex phase and motion between settings are additional unknowns.

## Can the six observers perform this measurement yet?

On the [Level 4 chart](six_radii.md) of `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `c2a013ac6c3938ee4dbab0f85574ebc0a70fc56f27e40c41aec6dae0c574fae6`, the test re-reads every incident seam of all six holders. All six seams have face 105 on both sides, with opposite orientations. The corresponding transverse field differences are zero for every pulse. A single face reading is common to all six. A separate one-site colour signal also fails. Each colour has frequency 1/3 at every holder for every singlet. The changing information is in the joint comparisons.

This excludes direct delivery through these transverse seam differences and one-site frequencies. It leaves other instruments open. An outside field receiver would have to assign distinct calibrated response records to the three locations while retaining the material comparison. The [timing controls](../row_27/steady_light.md) rule out simply using the first colour tag as a direct flight. Even after a ruler passes, a measured shape change must be separated from intrinsic curvature on proper balls.

## Reproduce

The forecast, clock inversion and field access tests use the files in this directory. The optional `replay()` uses the separate construction experiment `research/conformal_path/normal_translation.py` at SHA-256 `0b56b34ba5a72a531ed23daa144cce7d4c7c0979001ac869c6ee2e61b9d271be` if that work in progress is available. It uses two scrambled quadratures with 262,144 points per branch.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -m "$m.field_shape"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$m.test_field_shape"
~~~
