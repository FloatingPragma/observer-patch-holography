# How many directions can repeated terminals distinguish?

**The [three-home survey](three_homes.md) has six geometric directions, but adding two terminal readings gives only five independent curvature tests.** One replacement recovers a sixth on a restricted panel. The omitted direction then provides a check of the interpretation.

[Exact calculation](three_rank.py) · [Ranks and new taps](three_rank.json) · [Independent tests](test_three_rank.py)

## 2b · Where the information goes

Use the ordered receivers of [the Level 202 registration](three_homes.json), manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. Number placements from zero. The first five are O,X,Y,Z,W. At a flat blank with separations scaled by r, a physical spatial geodesic comparison gives the [two leading slopes](../row_26/screen_curvature.md) −r⁴k/3 and 2r⁴k/3 for the closure squares L,J of each plane. Here k is the curvature change evaluated on the wedge of the two blank vectors. The geometric matrix has rank six. Removing the common wedge scale diag(1,√3,√3) gives determinant magnitude 8.

Now let each slot contribute an arbitrary value per unordered pair of its terminals, zero on coincidence. Sum the two corresponding values to form each squared chord. For either C=L or C=J the reports satisfy exactly

    C_XY − C_XZ − C_YW + C_ZW = 0.

In the first slot X and W coincide, as do the corresponding corners for XY and YW, and for XZ and ZW. In the second, Y and Z coincide and the corners cancel in the other pairing. A true geodesic reading with this additive law would require δRic_xy=δRic_xz at leading order in the registered axes. For instance the positive form (w_x+w_y)² on the scaled wedge coordinates violates the identity by −2.

| Tested planes | Placements | Chords | Distinct nonzero legs | Rank of L,J together | After J+2L=0 |
|---|---:|---:|---:|---:|---:|
| XY, XZ, YZ | 10 | 24 | 31 | 6 | 3 |
| Original six | 17 | 46 | 50 | 10 | 5 |
| Replacement six | 15 | 44 | 56 | 12 | 6 |

The last column subtracts the rank of J+2L from the joint rank. For the leading fixed-volume area coefficient the three perpendicular planes suffice, with δScal=2(kXY/3+kXZ/3+kYZ). This requires the same geodesic calibration and remainder bounds.

## 2a · A discriminating change of measurements

Replace ZW by the plane through placements 8,9. Its sum and opposite half-sum are placements 5,11. The four report numbers in this order are 2390, 3732, 3729, 2377. No new station is needed. Five new chords using six new reciprocal legs are minimal among single plane replacements keeping O, the scalar triple and both corner tests on these 17 placements. The test enumerates this class. Requiring ZW as well restores the original restriction.

On matched copies the six extra [signed field transfers](mark_fields.md) first reach a nonzero slot in two or three continuing writes, with largest absolute coefficient at least 1/243 in either direction. Using the sum of squared counts as distance squared gives L=3, J=−5 on the new plane. This fails already on the blank. The rank counts the possible independent inputs to the test. It grants no physical length to a write.

## A stronger check if the rule is universal

For each chord ij allow any first-order station motion, contributing (x_i−x_j)·(v_i−v_j) with constants absorbed into v. Project the six wedge columns onto the left nullspace of the combined terminal and motion matrix. Exact row reduction gives one restriction on the original chords and none on the replacement. If the *same* additive rule must fit **all 136** chords, including unsurveyed ones, the symmetric wedge form K obeys

    Kxx = Kxy = Kxz = 0,    Kyy = Kzz.

Both remaining directions are attained algebraically. The two planar projections (X,Y±Z) give squared determinants (w_z∓w_y)², each consistent per repeated terminal. This leaves no nonzero isotropic curvature. For actual Euclidean squares in both planes even these slopes vanish, since the sum is a squared Euclidean range in the direct sum. The hypotheses concern leading changes from a common flat blank. No source variation or 136-chord survey is inferred.

Run `.venv/bin/python -B -m model.candidate_laws.reciprocal_seam_v4.openwave.row_27.three_rank` from the repository root.

## A separate check for directions

Can the observers calibrate a symmetric directional metric from one quadratic reading along each line? Use the six monomials X², Y², Z², XY, XZ, YZ on the signed offsets before the √3 axial rescaling. Scaling a nonzero line does not change rank. This is a different test from recovering curvature on wedges.

* At the [original optical origin](../row_26/screen_curvature.md) the six sum directions give rank five. The invisible polynomial is −3X²−3Y²+2Z²+6XY−XZ−YZ. Reports 2388 and 30 give opposite vectors on a seventh line that removes the ambiguity.
* At 2381 the six original sums have rank six. The replacement repeats the line through placement 5 and leaves rank five for this task. Keep the sixth original line for blank calibration, or add the pair 1500 and 3663, or 2382 and 2415. Each pair has opposite displacements and both terminals resolve two surface directions. [Exact checks](test_three_rank.py) verify the alternatives.

These are available directions in the registered chart. A claim about observed bearings requires independent readings on these lines. The blank calibration adds no requirement that the unused plane follow the same driven additive rule.
