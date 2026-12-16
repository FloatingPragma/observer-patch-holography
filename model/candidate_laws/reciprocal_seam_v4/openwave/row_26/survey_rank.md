# Which seven markers can measure the area change?

**Moving one range marker to the branch beside 2 makes all six spatial curvature components distinguishable in the proposed survey.** With the original seven markers even perfect ranges could miss a change of the leading area at fixed volume. The shortest comparison uses seven markers and sixteen pair slopes. It requires a physical range measurement independent of the moving visitor.

[Exact survey](survey_rank.py) · [Marker names, matrices and weights](survey_rank.json) · [Independent motion check](test_survey_rank.py) · [Lean](SurveyRank.lean) · [Minimum proof](survey_minimum.md) · [Curved controls](survey_controls.json)

## 2a · What to prepare and compare

Use the [six neutral holders and charge branch X](charge_profile.md) on 1235, Level 202 r13952, shot zero, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Keep the neutral experiment and the visiting charge experiment unchanged. The observers compare the same preparations on fresh copies. [One earlier range](range_profile.md) detects a source change that both later means miss. Keep the two equal-total profiles and their zero-profile controls.

For the **separate spatial measurement**, match the central event at 1, the other markers and their records on a common rest section. Use the same event matching and preparation dial across trials. Each observer counts its own writes and matches events, including waits, before comparing readings. Require a calibrated squared geodesic range at each listed pair and its first change with preparation. Correct timing offsets independently. The marker registration uses these ten positions in units of the reference step.

| Marker | 1 | 2 | 3 | 4 | 5 | 6 | X at 3 | Y at 2 | W at 4 | Z at 5 |
|---|---|---|---|---|---|---|---|---|---|---|
| x | (0,0,0) | (0,1,0) | (0,1,−1) | (0,2,−1) | (−1,2,−1) | (−1,3,−1) | (1,1,−1) | (−1,1,0) | (0,2,−2) | (−1,2,0) |

The [colour comparison](survey_marks.md) uses the common electric-slot convention. Its Gram G has ones down the diagonal and −h elsewhere, h=1/√5. Keep the full physical identification of G as a hypothesis. At Y use holder 1370901771. Neither the original 123456X measurements nor the 12356XY proposal uses the disputed Z turn.

* **Keep all six main holders.** Replace X with Y for ranging. All 21 squared-range slopes determine the full spatial curvature variation to leading order. For its trace, omit 25 and 4Y. This moves no source or charge.
* **Reuse existing physical ranges if available.** Given all 21 at 123456X, add 1Y, 2Y, 3Y, 5Y and XY. Five additions suffice and no four do. The [table](survey_rank.json) lists all nine working sets of five. They require the same station motions across comparisons.
* **Start from scratch.** Use 1,2,3,5,6,X,Y. Measure 12, 13, 15, 16, 1Y, 23, 26, 2X, 2Y, 35, 36, 3X, 3Y, 5Y, 6Y, XY. The [weights](test_survey_minimum.py) recover the trace. The [minimum](survey_minimum.md) applies to these ten possible markers with arbitrary first-order motion and arbitrary spatial curvature, on the shared slot convention. A second panel adds an independent check of the common trace if its errors permit. Do not combine panels with incompatible source preparations or clocks.

## 2b · Why the original geometry misses a curvature change

Let the reference positions be r B xᵢ with BᵀB=G. At a flat blank in a smooth three-dimensional section write δDᵢⱼ for the change of squared distance and uᵢ for arbitrary position velocities with respect to the preparation dial. In normal coordinates, to leading order,

    δDᵢⱼ = 2r [B(xᵢ−xⱼ)]·(uᵢ−uⱼ) − r⁴ vᵢⱼᵀ K′ vᵢⱼ / 3,
    vᵢⱼ = xᵢ × xⱼ,     K′ = det(G) B⁻¹ K B⁻ᵀ,
    K = (δScal/2)I − δRic,    δScal = 2 tr(G K′)/det(G).

The [normal-coordinate expansion, eq. 11.21](https://arxiv.org/pdf/0903.2087#page=21) gives the curvature term with a positive sectional sign on a sphere. The cross product changes by det(B) B⁻ᵀ. See the [geodesic derivation](tetra_ranges.md) for the assumptions. Control differentiated remainders, blank uncertainty and calibration on each pair. A curved reference requires accounting for the background terms and for the motion of the reference bearings. A [constant-curvature comparison](vacuum_tetra.md) gives an example under stronger assumptions.

**Explicit ambiguity.** On 123456X change K′₂₂ by one. Set uᵢ = r³ B⁻ᵀ tᵢ / 6. Use t=0 at 1 through 4, (−1,0,1) at 5 and 6, and (1,0,1) at X. Every pair has (xᵢ−xⱼ)·(tᵢ−tⱼ) equal to the second cross component squared. All 21 leading slopes vanish while δScal changes by 2/det(G). A three-dimensional hull alone cannot resolve this.

## 2b · How the extra branch fixes the ambiguity

Choose any two affine dependencies a,b of the markers. Each sums to zero and has zero weighted position. Weight pair ij by aᵢ bⱼ+aⱼ bᵢ. Summing cancels arbitrary motion at every station. These sums exhaust all motion-independent linear readings. Indeed, put the negative row sums on the diagonal of a symmetric weight matrix. Equilibrium at the stations makes its range lie in the affine dependency space. Symmetric products of a basis span that space of matrices.

Seven markers spanning three dimensions give three dependencies and six products. For X the resulting table has rank four and never sees K′₁₂ or K′₂₂. For Y use dependencies

    (1,−1,−1,1,0,0,0), (1,−1,0,0,−1,1,0), (−1,0,1,0,−1,0,1).

Contract the slopes for products 11,12,13,22,23,33 in that order. The table on the three diagonal and three doubled off-diagonal components has determinant −8. The [finite proof](SurveyRank.lean) inverts that table. For the area alone call the six **raw** sums a,b,c,d,e,f. Write T=(1+h)[3(b−a)−d−e]−f/2. Then

    δScal = −6 T / (r⁴ det G),      δA at fixed volume = 4π T / (5 det G).

The second formula is the leading change for a **geodesic ball** of volume 4πr³/3. It follows from δA = −2πr⁴ δScal/15 in three spatial dimensions, [Jacobson, eq. 5](https://arxiv.org/pdf/1505.04753#page=2). The ball and the polyhedral hull are different objects.

**Precision and controls.** With total slope error ε at each pair, the 16-pair weights give |error in T| ≤ 25.84 ε. The Y panel retaining all six main holders gives ≤ 64.79 ε. Include correlations through a worst-case sum and bound the area expansion remainder separately. At r=.04 the shorter panel amplifies a squared-range slope error by about 2.74×10⁸ in δScal. [Numerical controls](survey_controls.py) use moving stations, both signs of constant curvature and the product of a curved surface and a line. The [checks](test_survey_controls.py) recover the supplied rates 0, 6, −6 and 2 within 1.6×10⁻⁹ after extrapolation at the tested steps. This is a control of the calculation, with no inferred detector precision.

**Open premise.** On the registered tree, [fixed receiver rotations](colour_range.md) give exactly zero conditional distance change for a sharp single visitor. A test that constructs Euclidean distances anew from those rotations also cancels *any* differentiable marker motion. Establish a true geodesic response or prove that an independent recorded comparison implies it. Then compare its sign and strength to the same source at fixed volume with the stated errors. A single spatial trace still requires the appropriate rest-section, stress, clock and coupling hypotheses to imply a prediction for free fall or light.
