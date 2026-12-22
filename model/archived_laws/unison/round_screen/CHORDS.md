# Six settings can conceal a gain error

**2a → 2b.** In a conditional reading of the 4804, 9804 and 13804 records, a clock-based estimate of the scalar gain gives about 2–3% error on an additional reconstructed separation. A constant gain gives about 21%. The initial rational extrapolation fails an analyticity check. A second construction below preserves positivity by imposing a specific spectrum. The full matrices still fail the exact consistency test. The comparison checks a decoder with extrapolated depth and time dependence. It does not supply fifteen direct quantum measurements.

[Plan](CHORD_PLAN.md) · [Six-setting reader](chords.py) · [First result](chords.json) · [Second reading of gain](gain.py) · [Repeats](gain.json) · [Checks](test_chords.py)

## An exact consequence of sharing the same scalar unit

In the ideal [cylinder reconstruction](LATITUDE.md), let ηᵢ be the optical time and Nᵢ a unit vector in four spatial embedding coordinates. For noncoincident, non-null settings, the signed reciprocal of the unfiltered two-point function, in the stated dimensionless units and with positive detector factors gᵢ, is

    Dᵢⱼ = 2[cos(ηᵢ−ηⱼ) − Nᵢ·Nⱼ]/(gᵢgⱼ).

Complete its diagonal by zero. Write U for the matrix with rows (cos ηᵢ, sin ηᵢ, Nᵢ) and J = diag(1,1,−1,−1,−1,−1). Suppose U has column rank six. The [OPH six-setting result](../../../../paper/recovering_observer_spacetime_and_einstein_dynamics_from_overlap_consistency.tex#L1964) gives the candidate curvature on six independent rows. More settings test whether a single curvature works.

**Claim.** For K>0 the entire chord table admits a four-dimensional de Sitter realization of curvature K precisely when

    gᵢ = a cos ηᵢ + b sin ηᵢ + c·Nᵢ,     K = a²+b²−|c|².

Indeed the proposed unit Gram matrix 11ᵀ−KD/2 is congruent by diagonal scaling to ggᵀ−KUJUᵀ. If g is outside the column space of U, the augmented matrix [g,U] has independent columns, giving five positive and two negative eigenvalues. Otherwise let g=Uv. The nonzero inertia comes from vvᵀ−KJ. This rank-one update of −KJ loses one rank precisely at vᵀJv=K by the determinant lemma. Since −KJ has four positive and two negative directions and the update is positive, the singular case leaves four positive and one negative. This is exactly the required Gram factorization. The original Gram diagonal is one.

At the first epoch take four affinely independent equatorial bearings with the same gain. This forces the first three entries of c to vanish. At a second epoch take opposite poles with a common gain. This forces the last entry to vanish. With two independent optical time rows, these six settings span all six columns. **Every positive pair of common gains at those two times then returns a positive K.** A third epoch tests a prediction. Its gain must lie on the sine and cosine combination fixed at the first two times. At fixed time this result assumes the same calibration at the proposed poles as elsewhere. On a positive interval that combination is a shifted sine. The corresponding metric is the [de Sitter branch](INTERVAL.md) if scalar units also set the physical lapse and ruler.

## What the reader uses

* The [clock pair](NEIGHBOURS.md) on corners 163 and 166 yields optical η through its measured tail contrast. The [pulse product](RADAR.md) on corner 0 independently supplies a rate w in the sense of using a different column, while all three signals share one wave. Test **g = w₈₇/w**. The assumed conversion is that a dimension-one scalar has the inverse clock-rate gain per optical time. That is a physical assumption. No reference scalar was transported.
* At age 77 use equatorial directions from corners 253, 552, 526 and 283, nearest to a tetrahedron in the supplied chart. At ages 99 and 85 use the hypothetical north and south poles at each age. These are settings for the reconstructed correlation, with no observer installed at a pole. The ages count local active writes relative to the 96-count prefix. They include the 12-write filter delay.
* Use the [two impulse responses](READINGS.md) through degree four. Here assign integer bulk energy labels after the dispersion check. For each pair obtain the five coefficients a₀,…,a₄ of the bulk series z Σ aₙ zⁿ by the stated latitude transfer. To infer an unfiltered reciprocal assume a rational continuation a₀z/(1+bz+cz²). Set b = −a₁/a₀ and c = b²−a₂/a₀. Check aₙ+baₙ₋₁+caₙ₋₂ for n=3,4. At z = exp(−iΔη) record the imaginary residual and take the real part of the reciprocal, then divide by gᵢgⱼ. On 4804 the largest residuals are 0.02158 in the recurrence and 0.00276 in the imaginary part. Finite data do not justify unique continuation. Adding an arbitrary term starting at degree five preserves all five input coefficients and can change the extrapolation.
* For the initial six settings S require two positive and four negative eigenvalues. Compute K = 2 1ᵀDₛₛ⁻¹1. For each extra setting i require Dᵢₛ Dₛₛ⁻¹1−1 = 0. Indeed Dₛₛ⁻¹1 is null for the training Gram. For the ideal kernel this cross check equals the predicted gain divided by the assigned gain minus one. Use the Gram pseudoinverse for the least-squares projection of the extra columns. Check both inferred unit norms before scoring the mutual separation. A small projected residual cannot repair an inconsistent column.

## Why the first continuation fails

For 4804 the unconstrained quadratic has a pole of modulus 0.93914 for an equatorial diagonal and 0.99826 for the pair of opposite poles. A polynomially bounded positive-energy expansion must be analytic inside the unit disk, so this continuation cannot be its exact covariance. Its extrapolated diagonal reciprocals are −0.004285 and +0.003598 before the prescribed zero diagonal. The files preserve the offending arguments and both diagonals. The following original test is a diagnostic of the reciprocal fit only.

## Original diagnostic

| Seed | K on six | K replacing second epoch by third | Cross defect | Unit norm defect | Extra chord error | Constant gain error |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 4804 | 1.0338 | 0.9669 | 0.0281 | 0.0519 | 2.56% | 20.72% |
| 9804 | 1.0329 | 0.9662 | 0.0277 | 0.0514 | 2.48% | 20.58% |
| 13804 | 1.0333 | 0.9716 | 0.0257 | 0.0470 | 2.37% | 20.64% |

K is in the chosen units. Neither scale nor constancy is independently established. The mutual pole entry was withheld algebraically from the Gram projection. Both its value and the other entries use the same two inferred kernels and gain at that epoch. This is one gain consistency check, with correlated diagnostics. The two repetitions were specified before inspecting their gain histories. Their durations and other diagnostics were already known.

With no slope channel the first table fails the curvature test on all three histories. Swapping rate and position preserves the approximate result. Narrowing just the central rate filter to width 3 raises the extra chord error to 7.35–7.64%. Assigning g = sin η by construction gives 0.14% on 4804. That small discrepancy measures the finite channel and extrapolation errors under an assumed de Sitter conversion.

Over the 21 interior ages, fitting the sine and cosine combination at the two endpoints gives RMS gain residuals 0.0393, 0.0435, 0.0394. A different direct comparison normalizes each fixed curve to one at age 87. Its observed RMS errors are 0.084–0.087 for constant gain, 0.044–0.050 for sin η and 0.046–0.052 for 1−(η−π/2)²/2. The latter two are close. The 25-sample windows overlap throughout, so these are descriptive errors. The [one-way comparison](NEIGHBOURS.md) and [conformal ambiguity](BULK.md) remain. A gain established by an independent reading, well-controlled continuation of the field and physical tests of the assigned directions are still needed.

## A positive continuation with stronger assumptions

A second calculation uses the first coefficient matrix H of the nonconstant angular line. Its angular degree-one part on the equator is proportional to the dot product of two bearings. The odd latitude line is proportional to the product of the two sines of latitude. Both coefficients are positive in this experiment. Thus H is the Gram matrix of four real components, proportional in the first three coordinates to the equatorial projection and in the fourth to the signed height. The code checks rank and positivity. Normalize Xᵢⱼ = Hᵢⱼ/√(HᵢᵢHⱼⱼ). Now impose

    Wᵢⱼ(z) = a₀ z/(1−2Xᵢⱼz+z²),     |z| < 1.

The poles are on the unit circle. Each coefficient a₀Uₙ(Xᵢⱼ) is positive semidefinite by the [three-sphere addition formula](LATITUDE.md#extension-from-the-equator), since these are inner products of unit four-vectors. This supplies a valid positive-frequency covariance as a function of optical time on the specified directions. It assumes the descendant spectrum. The first line fixes only directions after normalization, and the constant term fixes the common amplitude. For the equator and poles, normalization alone already fixes the intended direction cosines independent of the relative positive strengths. An imposed sine gain therefore returns the assigned geometry to rounding precision.

Test orders two through four against this continuation. Maximum absolute coefficient errors were 0.00830, 0.00912 and 0.00689. With the measured reciprocal-rate convention and width 4 the following errors remain.

| Seed | Initial K | K with third epoch | Cross defect | Norm defect | Extra chord error |
| --- | ---: | ---: | ---: | ---: | ---: |
| 4804 | 1.0341 | 0.9683 | 0.02790 | 0.05281 | 2.43% |
| 9804 | 1.0330 | 0.9670 | 0.02772 | 0.05213 | 2.39% |
| 13804 | 1.0338 | 0.9734 | 0.02543 | 0.04800 | 2.22% |

The discrepancy persists with a valid analytic continuation. The finite measurements alone still permit changing any untested higher positive spectral weight. A curvature determination independent of the chosen continuation, the clock-to-scalar conversion and the angular embedding is open.
