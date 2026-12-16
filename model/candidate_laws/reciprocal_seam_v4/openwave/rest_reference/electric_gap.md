# Is a separate rest term needed for the spatial gap?

**One contact predicts the apparent gap on all four uniform field settings.**
Even allowing a common change of gain, the data limit an additional constant
amplitude to **5.36% of the weaker normalized gap** in the model below.
Zero is compatible. This bound concerns a contribution to a splitting.
Any common rest energy carried by both branches remains invisible.

[Counts](electric_inputs.json) · [Inference](electric_gap.py) · [Intervals](electric_gap.json) ·
[Independent checks](test_electric_gap.py) · [Spatial experiment](spatial_gap.md)

## 2a · Two instruments, different observers

Both registrations use Level 202 r13952, release `20261203-electric-seams-v1`,
seed 2026120202, shot zero, manifest SHA-256
`da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`.
The Collider `charge-phase.json` has SHA-256
`66d1858f2291ac9478714ae54f793dc729ed556e267eb4a7185c843862965c16`.
The registrations and labels come from the archive. Counts are simulated
follow-ups with the same v4 dynamics digest as the spatial experiment.

* At (1370751994,1370751973,1370751981,1370751978) and separately
  (1370965879,1370965878,1370965884,1370965887) use two lowers then
  two vacancies, a balanced exterior and initial internal fields (0,f,0).
  The middle contact goes first on both paths. At its first continuing
  visit read the chance p of transfer to the third holder and, on
  separate copies, the odd exchange probability o including the field
  write. Every attempt counts. Take r=(½−o)/p.
* At the [nine other paths](spatial_gap.md) use one lower among seven
  vacancies, a different balanced exterior and the same f on the
  even links. Infer the positive spatial exponent κ from two exponential
  profiles. Use the separate time ports for the half-beat δ. Match by
  f only. The positive frequency branch and the repeating two-link
  description have to pass their checks.

For the first contact write the two-position generator after removing its
common phase as a matrix with diagonal −d,d and exchange −g. With
w²=g²+d², direct exponentiation gives p=(g sin w/w)² and
o=½−p d/g. Thus r=d/g without a dimensional clock. The extra parked
lower contributes the same price to the two placements. On the
alternating guide the sign of d reverses between consecutive links.
Multiplying the [two local gates](../row_02/three_cells.md) gives

    c₀ = 1−2pr²,       κ = 2 asinh |r|,       δ = 2 asin(√p |r|).

This is a transfer of the *measured ratio* under the same local contact
law. All eight predictions for p, κ and δ overlap the spatial intervals.
In the independent control, exchanging the two field magnitudes misses
both κ and δ on both paths. These comparisons share one registered law
and field choices. The two paths do not supply independent particle species.

## 2a · Allow extra terms, including cancellation

Form X=(1−c₀)/(2p) from the spatial readings alone. X=sinh²(κ/2).
Allow an unknown real gain a on the electrical input, an additive
signed term b and an independent term h in quadrature, common across
the four settings. Test the class

    X = (ar+b)² + h²,        A = b²+h².

The additional normalized amplitude at zero electrical input is √A.
A destructive interference term 2abr on one sign can increase the
reading on the other sign. For opposite readings r<0<s set

    B = (s Xᵣ − r Xₛ)/(s−r),       R = −rs.

Then B=A+a²R. For a=1 use B−R. Otherwise do this once on the weak
pair (−2,−1) and once on the strong pair (−3,0). The intercept is
(B_weak−t B_strong)/(1−t), t=R_weak/R_strong. B lies between the two
measured X values. The intercept decreases with t in these separated
intervals. The code also checks all three-point interpolations.

| Receiver | Maximum √A/√X at f=−1, a=1 | Maximum with a free |
|---|---:|---:|
| 1370751981 | 4.43% | 5.36% |
| 1370965884 | 4.29% | 5.32% |

The bounds are rounded up for each receiver separately. Use 2³⁶
simulated trials per probability. A union bound over 16 binomial
frequencies at 99% gives error √[ln(3200)/(2·2³⁶)] plus 10⁻¹², below
.000007664. Propagate the intervals including the [conditional spatial
error budget](spatial_gap.md). This coverage is conditional on those
spatial tolerances and correct preparation and contact calibration.
It is not a confidence interval for a physical mass. An arbitrary
field-dependent term lies outside the test. The nonzero gap of the
integer settings alone cannot establish a separate mass at zero
detuning. Both signs are essential for the stated constraint.

~~~sh
m=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$m.electric_gap"
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$m.test_electric_gap"
~~~

The optional `--packet FILE` rebuilds the counts from the pinned source.
