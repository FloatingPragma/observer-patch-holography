# Can any Level 2 observer sample the sky evenly?

**2b · No holder in observer 0's 317-member component can do so in the [calibrated chart](slab.md).** Even allowing any subset of the other 316 holders, no probability weights reproduce both the first and second angular moments of a uniform sky. The [Level 4 control at 147](slab.md) can. This limits one way of estimating an angular average at Level 2. It leaves signed reconstruction, other receivers and other calibrations open.

## The comparison

Use the [equal-link survey](slab.md) and the [interval reconstruction](test_slab.py) from release `20261203-electric-seams-v1`, Level 2, seed 2026120113, run manifest SHA-256 `1224d7926950ec05890252f9d3f1fd155bd05520b7ec89dd8f98c8635c094594`. The registered contacts come from first receipts. The chart adds simulated follow-up comparisons, a shared port calibration and the equal-link averaging rule. Here each candidate centre compares unit directions r = (x,y,z) to the other sites, obtained by normalizing coordinate differences. These are inferred bearings. We have no independent measurement of light directions or proper areas in this comparison.

For a chosen centre take any nonnegative weights summing to one and write E for their average. Exactness on constants, linear responses and quadratic responses asks for

    μ = E[r] = 0,       D = E[rrᵀ] − I/3 = 0.

We allow every range and ignore any extra restriction from the detector or schedule. The result therefore covers all distance cuts on these bearings. No elapsed time enters.

## Four checks on the 100,172 ordered bearings

Project the directions onto a unit axis, writing t for the projection and l,h for the extreme values with zero included. Since (h−t)(t−l) ≥ 0, the second moment satisfies E[t²] ≤ (l+h) E[t] − lh. An exact average needs −lh ≥ 1/3. The [test](test_whole_sky.py) checks the following axes in order in the frame of [the signed survey](slab.py). Each row lists newly excluded centres.

| Axis before normalization | Centres with −lh < .32 |
|---|---|
| (0,0,1) | 308 centres |
| (1,0,6) | 95, 96, 103, 167, 245 |
| (1,1,10) | 11 |

For the remaining centres 2, 91 and 92, use one quadratic function of direction,

    F = 27z² − 34xz − 40yz − 12xy − x² + y² − x + y + 10z.

Every available bearing at these three centres gives F < 8.82. The full-sky average would be 9. These inequalities use the interval bounds on positions. The search for coefficients used approximate positions and linear optimization. The proof checks the displayed coefficients directly.

## How close can the average get?

Every choice of centre and probabilities gives **max(‖μ‖₂, ‖D‖_F) > .0033**, using the Frobenius norm for D. If both errors were at most ε = .0033, the projection bound would give 1/3 ≤ .32 + 3ε because |l+h| ≤ 2. That fails. On the three remaining centres write F = 9 + rᵀAr + bᵀr with

    A = [−10  −6 −17]      b = (−1,1,10)ᵀ.
        [ −6  −8 −20]
        [−17 −20  18]

The trace vanishes. Cauchy–Schwarz then gives |E[F] − 9| ≤ (√1938 + √102) ε < .18, contradicting the measured range of F.

This also excludes exact averaging if each unit direction is moved by at most .0023 in Euclidean distance. Under a change from r to s the projector difference has squared Frobenius norm 2(1−(r·s)²) ≤ 2‖r−s‖₂². The same probabilities on the original directions would have both errors below .0033. This tolerance applies to the directions themselves. A positional uncertainty needs conversion using each separation first.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.row_26
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_whole_sky"
~~~
