# Can two mobile lowers share a conserved reading on four holders?

**Yes, with a detector calibrated for this guide.** Two sharp starts give 3.02688726 and 2.27395221 at each tested sweep boundary. Each detector term uses at most three consecutive holders. The proof gives existence of a nonconstant conserved comparison. The choice of weights and its use across guides are separate questions.

[Calculation](locality.py) · [All detector settings and reports](locality.json) · [Independent checks](test_locality.py) · [One-contact prices](DETUNE.md)

## What the four holders do

Number 24, 2, 5, 21 along the path by 0, 1, 2, 3 for this calculation. Link priorities are 23, 10 and 11. The middle visit M precedes the two disjoint end visits E. At each holder count continuing records from release including waits. Compare every second count, just before M. The [registered generator](../../SPEC.md#the-local-comparison) charges all three internal links in both visits.

Prepare two lowers and two identical colours. In basis order a,b,c,d,e,h the lower positions are 01,02,03,12,13,23. Start a with left-to-right field readings (−2,−5,−3) in thirds. Hold colours at 27, 7, 23 and 20, with readings −1, −1, −2 and −1 on 24→27, 5→7, 21→23 and 23→20. Other exterior links read zero. The replay checks wiring and charge balance on all six alternatives. The neutral control replaces the lowers by uppers, the colours by vacancies and all fields by zero.

Forbid entries ah, ae, bh, be and cd and their reverses. Exactly these pairs change both endpoints. Every remaining pair agrees at one endpoint and therefore on its incident flux. Within this fixed inventory, the other three labels determine the omitted one. Each allowed pair comparison can thus be restricted to a triple with the corresponding electric writes. This statement applies within the specified sector.

## Why a nonconstant conserved comparison exists

M and E are symmetric unitary matrices because both generators are real symmetric. With U = EM the antilinear involution Jv = E conjugate(v) sends U to its inverse under conjugation. Hence it preserves every eigenspace of U. Choose an orthonormal basis fixed by J in each one, using real and imaginary parts relative to J. For a column v with multiplier λ,

    v = E conjugate(v),       Mv = λ conjugate(v).

Assign six real weights to these columns. The weighted sum of their projectors commutes with U. The forbidden entries impose at most four real conditions.

* E leaves a and h individually fixed up to phases. Thus vₐ conjugate(vₕ) has a common phase up to sign. Call its signed real factor p. Row a of U couples only a,b. Row h couples only h,e. The off-diagonal couplings are nonzero because the two middle exchange angles √(g² + detuning²/4) lie between 0 and π for g = π/4. Solving the two rows expresses v_b and v_e as affine functions of λ times vₐ and vₕ respectively. The four products between these two pairs therefore vanish in the weighted sum if its moments of p, p Re λ and p Im λ vanish.
* M leaves c,d individually fixed up to phases. From Mv = λ conjugate(v), the phase of v_c conjugate(v_d) is again fixed up to sign because λ cancels. This costs at most one more real equation.

At least two real dimensions survive. The identity is conserved, so some conserved reading is nonconstant. Adding a constant can always make it positive. The numerical calculation below needs no such shift.

## How the weights were chosen

Write X for identity minus full exchange, and F for the internal square sum divided by 108. Use a supplied calibration rule. Project the following candidate onto the conserved Hermitian matrices with the forbidden entries zero, minimizing Frobenius distance.

    R = X_middle + X_left + X_right + M†(X_left + X_right)M + 2F/g.

For separate end contacts the candidate is the sum of their two one-link prices 2X + 2F_link/g. This already commutes with E, including any fixed middle flux phase. Projection leaves the sum intact. Disconnected trials hold the middle reading fixed within each block. Connecting the middle permits corrections on either triple. No continuous interpolation of the middle coupling is assumed.

The neutral control returns R unchanged. In the charged trial the map L ↦ U†LU − L on the 26 real detector coefficients has numerical rank 24 at threshold 10⁻¹¹. The smallest resolved singular value is .193094. The projected reading has minimum eigenvalue .373602 and residual Frobenius norm below 2 × 10⁻¹⁴. The rank and numerical positivity are computational checks. The dimension bound above does not require numerical rank.

## Reading the calibrated detector

On separate terminal copies record the six position probabilities p and, for each of ten allowed pairs i,j, the probabilities |vᵢ − z vⱼ|²/2 at z = 1 and i (imaginary unit). Subtract the first from (pᵢ+pⱼ)/2 and subtract that half sum from the second to recover the real and imaginary parts of conjugate(vᵢ)vⱼ. Weight these and the six probabilities by the deposited Hermitian matrix. The pair analysers and phases are supplied. Each probability includes every launch.

| Lower positions at release | Raw R at release | Raw after one sweep | Projected at sweeps 0, 1, 4, 12 |
|---|---:|---:|---:|
| 01 | 2.891696 | 3.198210 | 3.026887 |
| 23 | 2.329622 | 2.383763 | 2.273952 |

This gives a positive comparison on this guide, additive for the separated contacts. The coefficients depend on the complete sweep. A common local prescription across sectors, identification with work and a rest-energy calibration remain open.

## Replay

Prepared follow-ups on Level 1, release `20261203-electric-seams-v1`, seed `2026120113`, manifest SHA-256 `af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3`. From the research repository omit `--mounted` to check the deposited wiring alone.

    .venv/bin/python -B -W error -m model.candidate_laws.reciprocal_seam_v4.openwave.calibration.locality --mounted
    .venv/bin/python -B -m pytest -q -W error -p no:cacheprovider -o consider_namespace_packages=true model/candidate_laws/reciprocal_seam_v4/openwave/calibration/test_locality.py
