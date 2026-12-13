# A one-sweep energy test at the two smallest opposite biases

**Two prepared mixtures suffice on a four-holder guide.** The probability of the lower at holder 2 falls by 1/8 and at holder 4 rises by 1/8. The two inner probabilities and all neighbouring coherences stay fixed. Reversing the central electric bias reverses the electric cost of that same transfer. For any nearest-neighbour price with a common endpoint calibration, one trial must miss conservation by at least **1/54 radian per sweep**. No bound on the size of the kinetic terms is needed.

[Measurements](weak.json) · [Calculation](weak.py) · [Independent interval checks](test_weak.py) · [General endpoint argument](ends.md) · [Strong crossing](clean.md)

## Two counts on the same four clocks

Reuse the [Level 1 guide](../threshold_readout/README.md) 2–5–7–4, in that order, naming the positions 0 through 3. On fresh copies launch one lower among three identical colours, retaining the matching electric writes. Each holder counts continuing records from release, waits included. The first visit pairs 5 and 7. The second pairs 2 with 5 and 7 with 4. The exterior and faces stay fixed. Interference tests assume supplied coherent preparations, phase calibration and erasure of the path information.

Use the [three bypass loops](../probe_scale/README.md) with integer strengths (1,u,−1), u = ±1. The outer cut readings are ±2 and have constant square. The central reading is u−2 on the left pair and u+2 on the right pair. The [independent calibration](../threshold_readout/origin.md) transfers g = π/4 and χ = 1/108, including the waiting price. In two counts the electric difference between the endpoints is

    hᵤ = 2χ [(u+2)² − (u−2)²] = 4u/27.

Test any Hermitian mean Hᵤ with entries on the diagonal and between neighbours only. Require just (Hᵤ)₃₃ − (Hᵤ)₀₀ = k + hᵤ with k the same for both settings. Every neighbouring coefficient and both inner diagonal entries may depend arbitrarily on u. This includes corrections confined to the central pair. It allows the kinetic endpoint prices to differ, provided their difference is unchanged. The [longer path](ends.md) uses a different condition on the endpoint columns.

## What changes on the two mixtures?

| Bias u | Lower at 2, release → end | Lower at 4, release → end | Lower at 4 if launch positions marked | Electric gain per sweep |
|---|---:|---:|---:|---:|
| −1 | .308177 → .183177 | .195665 → .320665 | .221855 | −1/54 |
| +1 | .304335 → .179335 | .191823 → .316823 | .221855 | +1/54 |

These are net changes in receiver frequencies. A sharp lower at 2 cannot reach 4 in one sweep with this order. The two mixtures are designed separately for the two settings. Neither is selected by settlement.

For each pair of neighbours measure projections onto the sum and the quarter-turn sum of the alternatives, each normalized. Subtract half the sum of the two location probabilities. The remainders give both components of their coherence, up to the chosen phase sign. All six remainders and both inner probabilities agree between release and finish. The last two entries in each mixture record check the more distant comparison between positions 0 and 2. Its real remainder changes by more than .018 in both trials. Copying the launch position into an unread register removes the intended transfer.

So the price change on the unmarked trial is exactly (k + hᵤ)/8. At least one magnitude is ≥ 1/54. This is a test of a proposed fixed conserved mean. For instance, i(U−U†) for sweep U is conserved, but has a longer entry between positions 0 and 2. Extra work exchanged when the active contact changes also falls outside this inference.

## Nine local settings and a finite error bound

Use the nine rays in receipt order. First take single positions 0,1,3, then for j = 0,1,2 take (|j⟩ + z|j+1⟩)/√2 for z = 1,i. Let Pᵢ project onto ray i. For launch i, measure the terminal probability of j at release and again after one sweep on fresh copies. Set

    Mᵢⱼ = tr(Pⱼ U Pᵢ U†) − tr(Pⱼ Pᵢ),
    yⱼ = (Pⱼ)₃₃ − (Pⱼ)₀₀.

The first term uses the native release. The [tests](test_weak.py) separately enclose every difference with interval arithmetic from the two visits. Since these nine operators together with the identity span all allowed prices, write H = cI + Σ bⱼ Pⱼ. The changes on the nine launches are Mb. Thus yᵀM⁻¹ applied to the nine changes gives exactly the endpoint difference yᵀb.

For each offset the matrix B of differences rounded to millionths has maximum absolute row sum of B⁻¹ below 23 and ‖yᵀB⁻¹‖₁ below 11, checked with exact rationals. Allow .0001 absolute error on each probability, twice for forming the difference and twice again to cover all values consistent with a displaced reading. Including one millionth for rounding gives ‖M−B‖∞ ≤ 9 × .000401. The inverse geometric series then gives

    ‖yᵀM⁻¹‖₁ < 11 / (1 − 23 × 9 × .000401) < 12.

Consequently at least one of these eighteen launches gives an absolute drift **above 1/81 per sweep**, since the larger endpoint difference is at least 4/27. This alternative bound avoids treating an approximately unchanged coherence as exactly zero against an arbitrarily large price. It assumes the calibrated measurement operators span the specified prices and the electric scale is exact. Errors must include any launch and timing mismatch. If the electric endpoint difference has uncertainty, replace 4/27 by a lower bound on half the separation of the two differences.

## How to construct the two mixtures

Write Dⱼ = U† Pⱼ U − Pⱼ. Their Gram matrix Gᵢⱼ = tr(DᵢDⱼ) is −M−Mᵀ by expanding the product. Set

    w = G⁻¹ y,        Z = Σ wⱼ Dⱼ,        ρ = I/4 + Z/8.

These are source predictions at the registered gates. To prepare ρ one may draw its orthogonal eigenvectors with their weights. The gate phases in Dⱼ are supplied by the registered evolution. The frequencies that identify G alone do not implement the preparation.

The matrix Z has trace zero. Moreover tr(Z²) = yᵀG⁻¹y < 4. Indeed for J = (−B−Bᵀ)⁻¹ the rational checks give ‖J‖∞ < 16, ‖yᵀJ‖₁ < 8 and yᵀJy < 3.67. For the exact model frequencies the Gram error is at most e = 18/10⁶ in row norm. The inverse correction costs at most 8 e × 16/(1−16 e), leaving the strict bound. Hence ‖Z‖ < 2 and ρ is positive. Each terminal change is tr(ρ Dⱼ) = yⱼ/8, giving the endpoint transfer and unchanged neighbouring coherences. This exact result uses the model probabilities. The nine-setting bound above separately handles finite precision.

## Replay

The geometry is from release `20261203-electric-seams-v1`, seed 2026120113, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. The receipt describes simulated follow-ups. Omit `--mounted` to use the deposited chart.

~~~sh
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1
p=model.candidate_laws.reciprocal_seam_v4.openwave.rest_reference
.venv/bin/python -B -W error -m "$p.weak" --mounted
.venv/bin/python -B -W error -m pytest -q -p no:cacheprovider -o consider_namespace_packages=true --pyargs "$p.test_weak"
~~~
