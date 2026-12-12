# Can the measured lines reveal a common rest term?

**Spatial variation and closure account for all 25 lines in the archived records.** Near’s first 107 changes give a propagation coefficient of 1/9. The resulting recurrence predicts the remaining 2,893 changes there and 2,950 at Far after 50 local changes initialize Far’s history. All agree exactly. A new simulation with one unit moved between two initial loads separates all 27 directions, including two to which both archived listeners are blind. The full operator reconstructed from those circuit readings leaves no additional restoring term.

[Design](DESIGN.md) · [Results and named circuits](readings.json) · [Collider replay readings](circulations.json) · [Reader](measure.py) · [Independent check](check.py) · [Line catalogue](../README.md)

## The measurement

At radius 3,000 of Level 202, Near compares the outward reading at offset 1597173408 towards 1597173411 with the opposite reading at its neighbour. Far uses 1597173328 towards 1597173456. The instruments use thirds of e. The endpoint copies check a shared seam record. A sample labels an appointment after the opening of this field instrument. The cohort is parked and receives no further source. The declared aperture admits 27 hexagons and closes the exterior. These are different conditions from the [radius-7,904 pair test](../../free_field/README.md).

The neighbours can compare successive changes. A full receiver panel can also sum the readings in the listed orientation around each hexagon. Denote the vector of these circulations by u. With C the signed seam-by-face incidence of the named circuits, the spatial comparison is G = CᵀC. Each row gives six times the local circulation minus the adjacent active circulations. The exposed sides carry the prescribed closure. The temporal difference D acts as

    D uₙ = 2uₙ − uₙ₋₁ − uₙ₊₁.

Test the family D u = a G u + μ u with positive a and one μ. The dimensionless temporal symbol of a line is 2 − 2 cos θ = a λ + μ at spatial eigenvalue λ. A single line cannot separate the two coefficients. A nonzero rate at a fixed place can follow entirely from spatial variation and closure.

## An inverse using the archived records

The signed seam increments belong to the changing field channel C under the [declared source-free step](../../../../SPEC.md#electric-seams). For the spectral inverse assume these increments resolve the same temporal symbols as the corresponding spatial directions and have no other drive. This is a channel assumption. Neither coefficient value is supplied. The two [exceptional patterns](../../field/README.md) vanish at both listeners. The reader checks this exactly and checks that the remaining characteristic factor of G has 25 simple roots and is irreducible over the rationals. A nonzero rational listener row orthogonal to both exceptional patterns sees every one of those remaining directions in a suitable preparation. Its minimal polynomial divides the irreducible factor and cannot be constant.

Use Near’s increments 1 through 107. At the middle sample 54 take the 54 moments obtained by applying powers 0 through 53 of **9D**. The factor 9 clears the archive denominator, independently of the unknown propagation. In detail, if wₙ denotes the increment multiplied by 9ⁿ, one application gives the numerator 18wₙ − 81wₙ₋₁ − wₙ₊₁. Each application discards both endpoints. A mode contributes its central increment times the corresponding power of its temporal symbol. The 27 by 28 Hankel matrix has rank 25. Since there are at most 25 visible directions, independence of the Vandermonde columns on distinct roots shows the first column dependence gives the exact monic polynomial on the full visible set. A deficient, silent or single-rate calibration is refused.

Let X denote the 25 spatial eigenvalues and T the 25 roots recovered in time. Take means and variances over distinct roots with equal weight, from the first two coefficients of each monic polynomial. Positive a fixes the sign in

    9a = √(Var(T)/Var(X))
    9μ = mean(T) − 9a mean(X).

Every polynomial coefficient must then match under this affine change of variable. Substituting 18 − z − 81/z in the measured polynomial gives the order-50 recurrence on the scaled increments after clearing negative powers. The two forecasts use only initialized values and their own earlier predictions. This uses the same archive as the [54-increment line analysis](../README.md). It is a cross-check on those records.

An independent [echo inverse](../../../../openwave/row_02/field_mass/README.md#a-check-using-only-two-archived-pairs) permits a separate exposed-side coefficient b. It uses the contrast of two different side paths during the first six appointments. The [finite uniqueness proof](../../../../openwave/row_02/field_mass/FieldMass.lean#L38) applies because the initial side circuits are quiet, the named contacts and orientations agree and both first arrivals are nonzero. Its answer is a = b = 1/9 and μ = 0. The reader checks the 2,994 later Far increments conditional on Near. The two sets of predictions overlap.

## Could the archive miss a local term?

Yes. Take circuit 2, the loop through 1597173337, 1597173339, 1597173338, 1597173341, 1597173343 and 1597173342. This face has no active neighbours. On the reference opening its circulation is zero at every sample. Changing its restoring coefficient by 2/9 leaves the reference readings unchanged. The shifted equation is a deliberate sensitivity control.

On the [joint preparation](../changed.json) lower one load at 1597173337 and raise one at 1597173435. Keep enrollment, initial total load and the chart fixed. This adds sharp transfers of −3 on seams 14 and 91. A separately commissioned Collider run uses all 193 reciprocal readings at each appointment. For the same first two circulation vectors the altered law now changes the reading on circuit 2 at sample 2 from **−5/3 to −17/9**. The full panel recovers the planted coefficient. The initial two archived listeners remain insensitive to that isolated face.

To allow a different linear response on each direction, suppose only D u = H u for a constant linear operator on these 27 circulations. Let U contain the measured column vectors at samples 1 through 27 and V their measured second differences, using records 0 through 28. The original preparation spans just 25 directions. On the joint preparation U is invertible. Consequently H = V U⁻¹ is the **only** operator of this form, with no locality or common-slope restriction in this inversion. All 729 entries equal those of G/9. Holding this matrix fixed and starting at the last two available records predicts samples 29 through 60 of the joint run. Starting with just the opening and first sample predicts records 2 through 60 of the reference. All 864 and 1,593 circuit sums agree. These are held predictions for the matrix reconstruction on simulated data.

The independent reader checks the rank lower bounds by elimination modulo 1,000,000,007. Two missing directions give the reference upper bound. Walking the circuits in reverse across each shared seam verifies all 3,186 individual temporal differences directly. Two further synthetic controls recover a uniform μ = 1/9 at unchanged propagation, and separately a doubled propagation coefficient 2/9 at zero μ.

## Scope and reproduction

This recovers the declared response from exact rational records. The long inverse uses exact arithmetic and has no demonstrated tolerance to rounded inputs. The full-rank result is conditional on a closed linear second-order law, the stated appointment correspondence and unchanged enrolment. Extra drives, hidden degrees of freedom and different boundaries can change the inference. Identifying energy units, total energy above a vacuum, the rest frame of a moving material source or a particle species requires additional comparisons.

Run the following here. The first command needs only Python 3.11+ and these receipts. The second also needs the [parent dependencies](../README.md#reproduce), the Collider and mounted release `20261203-electric-seams-v1`, run `level202-r3000`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Override with `--archive DIR` pointing to observations and `--collider DIR` pointing to the Collider checkout. The circulation file stores signed integer strings in circuit order, one row for each sample n starting at zero. Divide by 9ⁿ for the measured sums.

```sh
python3 -B check.py
python3 -B measure.py --verify
```
