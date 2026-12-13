# Three broad variations predict the split tones and the sky

**The first two signed returns on each rim predict all six peak bins
in the two long records.** On Level 4 the same three variations predict
which five owner triangles face backwards. This takes a complete
survey of the enrolled sphere and a reference calculation on the same
ports with all gateways enrolled. The Level 202 aperture value alone
misses every peak by more than one bin.

[Replay](transfer.py) · [Results](record.json) · [Checks](test_transfer.py)
· [Level 202 measurement](../../light_area/collective/AREA.md)
· [Peak records](../README.md) · [Sky comparison](../SKY.md)

## What the receivers compare

On Levels 3 and 4 of release `20261203-electric-seams-v1`, each rim
group compares a circulation with parking at release and one free
comparison later. They pool just those two signed sums per rim with
observer 0. The [two-reading inversion](../README.md#why-two-readings-per-launch-calibrate-every-coefficient)
uses the oriented incidences and recovers kᵢ = h²/aᵢ = 2dᵢ.
These are simulated follow-ups with the registered c2 chart and c3
calendar. The fully enrolled chart is a supplied reference, computed
with the same calendar. The receipt binds both archives, the manifest,
the Level 202 comparison and the longer records by SHA-256.

Use the [broad electric minimum](../../light_area/collective/AREA.md)
on a closed surface by replacing the aperture's two transported slopes
with three amplitudes relative to the reference dipoles. This avoids
postulating a common tangent frame around the sphere. As a trial squared
frequency take μ = 8π/(N P) for N owner triangles and P = 1.527246230,
the lower endpoint of the prior Level 202 optical measurement. The
factor 8π comes from the round dipole formula. **The inequality below
allows other shifts.** How well it works measures the error in using
three optimized variations for the free response.

| Complete chart | Forecast peak positions, in bins | Bins in the record of 65,536 comparisons | Largest relative width in squared frequency |
|---|---|---|---:|
| Level 3 | 1132.512–1132.684, 1146.702–1146.794, 1204.460–1204.495 | 1133, 1147, 1204 | 0.0302% |
| Level 4 | 561.526–561.557, 569.919–569.936, 576.534–576.543 | 562, 570, 577 | 0.0106% |

The intervals are numerical evaluations of a finite inequality. We
checked residuals below 10⁻¹⁰ and used independent dense solvers with
the corner counts. The quoted digits have no interval-arithmetic or
measurement-noise guarantee. This is a retrospective comparison.
The line positions are predictions. Resolving each line in that
particular detector is a separate check in the long records.

## Finite transfer

Give each face mass 1/kᵢ. In mass-normalized coordinates the operator is
L = diag(√k) CᵀC diag(√k), for oriented seam incidence C. Its nonzero
eigenvalues are squared step-difference frequencies λ = 2(1−cos φ).
Use L for full enrolment and R for registered enrolment. Throughout
remove the respective constant directions, proportional to the square
roots of the masses.

A registered face potential pulls back to the same value on every
original face it joins. This preserves the mass norm since the measured
masses add. It preserves electric energy since the new internal drops
are zero. The corner labels identify the map J in normalized coordinates.
The replay checks both identities

    JᵀJ = I,     R = JᵀLJ.

Let Q be the orthonormal first three positive eigenvectors of L and γ
its fourth positive eigenvalue. Put B = JᵀQ. Any w with Bᵀw = 0 obeys
wᵀRw ≥ γ‖w‖² by lifting to the reference. Consequently the fourth
registered line is at least γ. For a shift μ below γ minimize

    xᵀ(R−μI)x    subject to    Bᵀx = c.

The three constraints have full rank here. The objective is strictly
convex along the free directions. The three unit settings give the
columns of Y with minimizer Yc. Put

    A = YᵀY,     K = YᵀRY,     δ = 1−1/λmax(A).

Since QᵀJY = I, A ≥ I. Let r₁ ≤ r₂ ≤ r₃ be the eigenvalues of K
relative to A. Here r₃ < γ. For each r solve for ℓ in [0,r] using

    f(t) = t + δ(t−μ)²/(γ−t),      f(ℓ) = r.

The code checks f(0) < r₁. The derivative
1−δ + δ(γ−μ)²/(γ−t)² is positive. The first three positive registered
lines, in order, satisfy **ℓᵢ ≤ λᵢ ≤ rᵢ**.

For the upper bound use the trial space spanned by Y. For the lower
bound write x = Yc + w, so Bᵀw = 0. Stationarity gives
wᵀ(R−μI)Y = 0. Only the component of JYc perpendicular to Q can pair
with Jw. Its squared norm is cᵀ(A−I)c ≤ δ cᵀAc. Completing the square
in ‖w‖ therefore gives, for t below γ,

    xᵀ(R−tI)x ≥ cᵀ(K−tA)c + (γ−t)‖w‖²
                         − 2|μ−t|√(δ cᵀAc) ‖w‖
                ≥ cᵀ(K−f(t)A)c.

At t = ℓᵢ the right side is nonnegative on a subspace of codimension
i−1. The minimum principle gives the claim. Convert either endpoint to
a bin with 65536 arccos(1−t/2)/(2π).

## A geometry check on the same three settings

Orthonormalize the three columns of Y to Z. Let V be the three actual
registered modes. Write sⱼ for the singular values of ZᵀV. The fraction
of squared norm of Z outside the first three modes, summed over its
columns, is Σ(1−sⱼ²). Each unit moved outside costs at least γ−r₃ in
the trace of the energy. Indeed the lost diagonal weights in the first
three eigendirections sum to that same amount and their energies are
at most r₃. Hence

    Σ(1−sⱼ²) ≤ η = Σ(rᵢ−ℓᵢ)/(γ−r₃).

For the [three-component sky field](../SKY.md) before unit normalization,
divide each row by √(3pᵢ), where pᵢ is its mass fraction. The least
mass-weighted mean square difference over one common orthogonal
alignment is 2Σ(1−sⱼ)/3. For η < 1 this is at most
2η/[3(1+√(1−η))].

| Chart | RMS bound | Recorded RMS difference | Winding magnitude | Reversed triangles |
|---|---:|---:|---:|---|
| Level 3 | 0.01516 | 0.00312 | 1 | None |
| Level 4 | 0.00847 | 0.00166 | 1 | 162, 194, 1617, 2347, 3576 |

The last two columns agree separately on both maps after normalizing
directions. The RMS bound alone does not protect small triangles from
flipping. The [winding calculation](../SKY.md#counting-the-winding)
checks each map directly.

## Which area transfers?

Define the area per owner equivalent to a **mean** round dipole by
8π/(N mean λ). The predictions give 1.58439–1.58466 on Level 3
and 1.64769–1.64780 on Level 4, in square light ticks. Both exclude
a direct copy of the Level 202 aperture value. Even after choosing
the best common squared frequency b, maxᵢ |λᵢ/b−1| is at least
(ℓ₃−r₁)/(ℓ₃+r₁), or 6.13% and 2.63% respectively. The minimax choice
would set b halfway between the two extreme lines.

Without any mergers the reference modes give δ = 0, collapsing the
bounds. With the actual mergers and μ = 0 the widths reach 3.33% and
0.73%. The [independent test](test_transfer.py) can replace the Level
202 input entirely. Set μ to the mean of those three static upper
estimates and solve again. Widths then stay below 0.022% and 0.0007%,
with the same reversed triangles. Thus the complete comparison
supplies the correction. An aperture alone does not.

This theorem predicts an intrinsic comparison on each tested sphere.
Its area is a frequency convention. Transferring it to a global Level
202 reading would require the corresponding global bounds. Even a
perfect intrinsic reconstruction leaves the [normal light response
and proper horizon attachment](../../vacuum_source/README.md) open.

From the repository root run

~~~sh
python3 -B -m model.candidate_laws.reciprocal_seam.openwave.row_28.spectral_area.rigidity.transfer
python3 -B -m pytest -q -p no:cacheprovider model/candidate_laws/reciprocal_seam/openwave/row_28/spectral_area/rigidity
~~~
