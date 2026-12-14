# Where did the energy go when the lower returned?

**A local comparison recovers the change of field energy over the complete Level 3 chart.** On the sharp launch the lower is back at holder 84 on 98.17% of trials after four counts. The field still carries .166280 above vacuum in the specified energy units. One face alone can give the wrong sign. The difference of the two driven faces, with neighbouring fluxes to undo the last field step, works on all four visits and six preparations.

**[Hold both stocks after the fourth visit](coast.md)** and keep the correlations of every outcome. The transverse energy remains constant through count 50 while the local signal falls and then rises again.

This is a test of the [experimental joint matter and field operation](ACTION.md). The registered v4 tree release holds the exterior fixed. Its scorecard grades and specification stay unchanged. Both the local readings and the complete comparison below are predictions of the same simulation. The checks distinguish what local information suffices for this calculation.

[Source and calibration](sphere_input.py) · [Full field](sphere_field.py) · [Readings](sphere_field.json) · [Local balance](two_faces.py) · [Local records](two_faces.json) · [Scalar reduction in Lean](TwoFaces.lean) · [Numerical checks](test_two_faces.py)

## What observers compare

Use observer 0's complete Level 3 enrolled field chart, release `20261203-electric-seams-v1`, seed 2026120113, mounted manifest SHA-256 `3d219cfc680b34b9ac5a66d3b6e870b5d0a23f1e7370322791dee0dac3801135`. The [input checks](test_sphere_input.py) select the first ordered nonbridge strict contact with the lower on the smaller address and three nearby positive singles, two directly adjacent. The two holders are 84 and 87, priority 31. The seam is 123. Its incidence on faces 40 and 41 is +1 and −1. Both have area one.

Prepare the isolated neutral inventory on that wiring. Hold the positives at 116, 344 and 119, omit all other exterior charges and supply the minimum-square electric mean at fixed divergence. Its reading on 84→87 is −.598089964609 thirds. The curl and mean magnetic flux vanish. Supply the parent c5 fluctuations. **Every time the lower changes from 84 to 87 add the actual +3 write** on the seam. Reprojecting to a gradient at the new position would discard the transverse disturbance under test. The archive supplies the stock pattern and contacts. The absolute field, isolation and repeated visits are experimental preparations.

Use four visits of that single contact, each with a full field step. Count matched continuing records on the participating clocks from release. Use fresh copies for each terminal question. There is no recorded path through the intermediate stops. Start on the lower at 84 with the upper at 87 (sharp), their exchanged order (other), the coherent normalized difference from the strict column (strict), or its sum control (plus). Also use the equal mixture of the two sharp launches (mixed). Its held copy (parked) disables exchange and lets the full field evolve freely in each word.

| Count | Lower at 87 on sharp | Sharp transverse energy | Strict | Plus | Mixed | Parked |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 0 | 0 | .040211 | .040211 | .040211 | .040211 |
| 1 | .498844 | .033458 | .062226 | .023019 | .042622 | .040211 |
| 2 | .991261 | .077439 | .114892 | .031271 | .073082 | .040211 |
| 3 | .491986 | .126375 | .174697 | .032724 | .103711 | .040211 |
| 4 | .018335 | .166280 | .214966 | .021703 | .118335 | .040211 |

Every energy column uses the transverse quadratic H_eff above vacuum in action-one units. Multiply by h = 1/3 for its angular cost per comparison. At count 1 all mixed and parked field means agree. Their energy difference .00241153660 is entirely in the fluctuations. [One terminal quadrature on either face](one_face.md) gives this difference on the first comparison. At the next count the same conversion on face 40 predicts −.001544 against +.032871 relative to the held copy.

## A local test that works again at the next count

Let C be seam by face incidence, A the diagonal face areas and s the active seam. Use electric E and raw magnetic flux b both divided by √18 from the parent convention. Let r = Cᵀ E. Take expectations of squared linear readings on separate copies. In a product of different observables use the symmetric product. The complete field quadratic including the static part is

    Q/2 = (‖E‖² + Σ_f (b_f² − h b_f r_f)/A_f)/2.

Vacuum cancels between the two stops. Call the terminal readings E′ and b′. To reconstruct the electric value immediately before the last magnetic shear set

    E* = E′ − h C A⁻¹ b′,        r* = Cᵀ E*.

These are **terminal quadrature settings**. No one stops a comparison partway through it. At either stop let B be the difference of raw fluxes on 40 and 41 divided by √2. Use R for the same difference of circulations before, R* for the corrected difference after. Measure the three squares below in order and include all attempts.

| Stop | Link | First face setting | Second face setting |
|---|---|---|---|
| Before | E_s² | (B − h R/2)² | (h R/2)² |
| After | E*_s² | (B′ + h R*/2)² | (h R*/2)² |

The corrected R* uses raw fluxes on faces **7, 37, 40, 41, 47, 127 and 128** and the two terminal circulations. This needs a calibrated joint quadrature over that neighbourhood. Separate sharp reports of noncommuting inputs could change the cross term.

Take after minus before in each column, giving Δ₀, Δ₁ and Δ₂. The field gain is (Δ₀ + Δ₁ − Δ₂)/2. To see why, substitute the terminal shear into Q. The terminal cross term becomes +h b′ r*. Away from the two faces, r* = r and b′ = b − h r. Each such term cancels. Only E_s can change in the first operation. The [finite scalar identity](TwoFaces.lean) proves these reductions for the stated update hypotheses. They extend to symmetric second moments by expanding each square as a symmetric bilinear form. For the last reduction the exchange writes only along the seam, so the normalized **sum** of the two circulations stays fixed through the first factor. The raw flux sum receives exactly its free update, since the two incidence signs cancel at every point in that factor. This removes the sum and leaves just the difference in the table.

Let p be the lower frequency at 87. The static energy changes by α Δp. Projecting the seam onto the gradient part gives

    α = [2J μ + J²(1 − Σ d_j²/k_j)]/(2κ) = .069896443451,

where μ is the unscaled starting mean, J = 3, κ = 18 and d,k are specified below. This assumes the calibrated exterior and fixed charge inventory. Subtract α Δp from the field gain for the transverse answer. The [receipt](two_faces.json) records those three readings before and after in units of 10⁻¹⁰. They reproduce the separate full-mode calculation on all 24 comparisons to within 4 × 10⁻¹⁰ after rounding. Absolute error ε per measured square and p gives at most (3 + 2|α|) ε error in a single inferred gain with fixed calibration.

## Why this still matters for a candidate law

The exchange price V = (π/2) times the odd rate is conserved together with h‖E‖²/2 in the first operation. The second operation preserves V because the exchange translation leaves the raw magnetic flux unchanged. Therefore ΔV = −h Δ₀/2. The **change of the proposed total cost** is

    Δ[h(H_eff + α p) + V] = h(Δ₁ − Δ₂)/2.

On the mixed preparation it is +.00080385, −.00145828, −.00101987 and −.00014707 radians on successive visits. No switch of active contact occurs. In the held control all four changes vanish. The first excess survives an absolute error of .0001 on each of the four face second moments. This localizes the failure of this particular additive energy even when the same link stays active. It does not establish a missing work reservoir, a gravitational source or an absolute rest energy. Testing another joint operation requires an independent account of what powers it.

## Recover the complete face records

Diagonalize A⁻¹ᐟ² Cᵀ C A⁻¹ᐟ² on the nonuniform subspace with axes U and eigenvalues k. Set d to row s of C A⁻¹ᐟ² U. Use the [interaction picture](ACTION.md#two-ways-of-calculating-the-same-readings) on four samples of this link, with the other word paying χ(J² + 2J E_s) and χ = 1/108 in the parent electric units. The occupied word carries its shift through every step, including when held. The full oscillator field outside the four sampled directions stays in its vacuum. Restoring its covariance is essential. See the [cutoff error](sphere_error.md) and the [direct single-contact integration](test_sphere_modes.py).

In the export, `transform` maps the four creation-plus-annihilation quadratures, their four conjugates and the tip indicator to x and centred momentum. The last column adds the terminal displacement J d/(√κ k) and its shear −hk/2 times that displacement. The vacuum is added separately. In face coordinates the following reconstructs any one count and arm.

~~~python
import numpy as np
from model.candidate_laws.reciprocal_seam_v4.openwave.joint_field import sphere_field as sf

z = dict(np.load("field.npz", allow_pickle=False))
t, j = 1, list(z["arms"]).index("mixed")
F = sf.face_factors(z, t)
mean = F @ z["mean"][t, j]
s, U, w = np.sqrt(z["area"]), z["axes"], z["omega"]
q, p = U / s[:, None], U * s[:, None]
zero = np.zeros((len(s), len(s)))
vac = np.block([[(q/(2*w)) @ q.T, zero], [zero, (p*(w/2)) @ p.T]])
cov = vac + F @ z["cov_change"][t, j] @ F.T
~~~

The order is face potential q then centred flux P̄. Raw flux is P̄ + h Cᵀ C q/2. When matching the tested Collider cap reader, exchange face indices 11 and 12 on both halves and both covariance axes. Verify the [chart digests](test_sphere_modes.py) first. These moments suffice for a specified quadratic modular energy. A general output may be non-Gaussian. Its entropy, the correct physical region and fixed-volume area response need separate justification.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.joint_field
.venv/bin/python -B -m "$p.sphere_field" --export field.npz
.venv/bin/python -B -m "$p.two_faces"
.venv/bin/python -B -W error -m pytest -q -o consider_namespace_packages=true --pyargs "$p.test_sphere_input" "$p.test_sphere_modes" "$p.test_one_face" "$p.test_two_faces" "$p.test_sphere_error"
(cd Lean && lake env lean ../model/candidate_laws/reciprocal_seam_v4/openwave/joint_field/TwoFaces.lean)
~~~

Use a fresh export path. Add `--mounted` to the first command to verify the original release manifest and data against the local archive.
