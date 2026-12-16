# Six directions of the same surface wave

**The pulse changes the magnetic power. All six directional responses stay fixed.** Six consecutive field records determine them without an extra launch. Six separate one-write probes agree. One independent clock ratio would now fix an area ratio in a specified surface model, even with an unknown magnetic gain.

[Data](surface_metric.json) · [Recovery](surface_metric.py) · [Independent scalar calculation](test_surface_metric.py) · [Finite algebra](SurfaceBalance.lean) · [Clock comparison](../row_27/matched_rate.md)

## 2a · Which observer records determine the coefficients?

Use the [three matched launches](face_derivative.md) m = −1, 0, 1. Add 1597170000 to the short addresses. Count the holders’ continuing field records from the outward transfers. After the third write return all three pairs, then continue for three more writes with the stocks fixed. Use fresh copies at each stop. Compare the six electric readings around A–G–X–Y–K–B–A (7764, 7767, 7765, 7786, 7787, 7784) in that order. Use the **post-return** input at count three. Let b denote the integrated magnetic answer inside, c the one across K→B. With the zero references removed, test

    bₙ − bₙ₊₁ = Σᵢ αᵢ Eᵢₙ,         ΔE_KB = β bₙ₊₁ − γ cₙ₊₁.

ΔE denotes the change during one field write. No contact acts on KB. Assume the displayed local linear law with fixed coefficients within each launch, allowing distinct fits on different launches. All three six-by-six matrices of electric readings are invertible. Six centre differences are minimal for six free coefficients in the first equation. The first two KB equations have determinant 79/9. They predict the third KB reading, zero. Imposing only equality of opposite coefficients instead gives a three-by-three determinant (−392+36m)/243. The first three writes then predict the next three magnetic differences from their measured electric inputs.

Every αᵢ, β and γ is 1/3 in the calibrated units. If b and c have different fixed gains, each **vᵢ = β αᵢ** is still 1/9. All electric links use common thirds. For input errors at most ε per raw answer in the tabulated units, the six-by-six inverse has maximum absolute row sum below 121. Thus the fitted α errors are bounded by 484ε/(1−726ε) for 726ε < 1. This follows by moving the six coefficient errors times the six input errors to the left.

**Independent probe.** After the return give one adjacent face a unit electric circulation on a marked copy, leaving the charges and magnetic readings fixed. Subtract an unmarked copy after one free write. The electric change on the **opposite** rim link is vᵢ. The marked face touches the centre just once and does not border the far face of that opposite link. The receiving difference therefore measures just the central response. The six marked comparisons verify all six products on all three sources without any magnetic readings. They require repeatable copies and supplied additional turns. Error ε on each signed reading gives at most 2ε on its product.

## 2a → 2b · The surface action and a clock test

For perturbations at unchanged charges write electric differences as oriented differences of neighbouring face potentials φ. This follows by adding the potential increments βᵢ bᵢ at the second half of each free write, starting from circulations. Eliminating b from the [first-order action](crossing_action.md) gives the scalar action

    I = ½ Σₙ [Σ_f (Δφ_f)²/β_f − Σ_links i αᵢ (φ_left−φ_right)²].

Each link is counted once. Static electric offsets and prescribed currents give additional linear and constant terms. They drop out of the quadratic perturbation action. For a local affine gradient on the six neighbours assign displacements dᵢ = (1,0), (0,1), (−1,1) and their negatives. This axial chart is supplied. Share each link square equally. The spatial coefficient G = ½ Σ αᵢ dᵢ dᵢᵀ divided by the kinetic coefficient K = 1/β gives

    V = G/K = ½ Σ vᵢ dᵢ dᵢᵀ = [[2,−1],[−1,2]] / 9,     det V = 1/27.

This is a local quadratic form on specified gradients. A continuum light cone still requires a long-wave correspondence. Increasing just the first opposite pair of spatial couplings by half changes the determinant to 4/81. Halving the field step everywhere gives 1/432. Both controls change the update on the same chart.

Suppose one minimally coupled scalar describes this patch, with zero shift, spatial metric q, area density A = √det q, proper duration N per field record and common normalization Z. Its kinetic and spatial densities are K = ZA/N and G = ZNA q⁻¹. Hence

    V = N² q⁻¹,        A = N²/√det V,        A₂/A₁ = (N₂/N₁)² √(det V₁/det V₂).

An unknown Z cancels. Changing the coordinate basis identically for both launches preserves this ratio. Doubling every proper length and duration doubles N and quadruples A while leaving V unchanged. An independent clock must transfer to these same appointments. The [material test](../row_27/matched_rate.md) bounds that ratio conditionally. The [time-dependent comparison](../row_28/surface_scale.md) tests two successive field appointments. This surface result supplies neither a radial direction nor a fixed proper volume in a reconstructed spacetime.

## Registration and replay

Simulated follow-ups on Level 202 r3000, shot zero, seed 2026120202, release `20261203-electric-seams-v1`, manifest SHA-256 `4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47`. The [52 additional signed rows](surface_patch.json) extend the [existing 493](rail_flux.json) from the same chart. The 545 address and neighbour triples also match the r13952 manifest `da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07`. Only the wiring transfers. The six magnetic inputs need five outer rings. The scalar check shrinks the computed region at each write to exclude any dependence on artificial boundary data.

Run `python -m model.candidate_laws.reciprocal_seam_v4.openwave.row_26.surface_metric` from the repository root. Append either mounted manifest path to check the archived rows instead of regenerating the receipt.
