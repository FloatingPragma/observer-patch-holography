# Row 19 · Dark matter: the extra-gravity observation explained without a particle

**Draft · HOLD · no ✅ requested.** This pull request would add a method note for row 19 on the Reciprocal Seam candidate and propose an observable-first criterion beside the published one. It requests no change to the M10 mark: the published test asks for "a stable neutral massive state", and this result answers the observation behind that test by a mechanism without a particle. A row computed on Reciprocal Seam also needs the pin move of the [re-pin draft](../PR_Repin_Reciprocal_Seam/PR.md). [Published criterion](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L121) · [M10 cell](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L454) · [The bar](https://github.com/openwave-labs/openwave/blob/3b8e70c20af310738568c9a94ff2d75aff651dab/MODELS.md#L45)

## What the row is about

Observers record more gravity than their luminous inventory accounts for: flat Doppler curves across galactic disks, extra shear behind lenses and the spacing of static clocks, each compared with the response of stars and gas at the coupling `G_N` calibrated on ordinary matter. A neutral particle is one hypothesis about the source of that excess.

## The OPH account

Observers who survey a region at fixed proper volume draw its entropy `S` and boundary area `A` from one budget of shared records, `S + ηA ≤ C(V)`. At a saturated reference every admitted variation obeys `δS + η δA = 0`, and ten observers in relative motion turn the three regional bounds into the Einstein equation `G + Λg = 8πG_N T` with `G_N = 1/(4η*)`.

The new step is this. Let the balance hold for the whole record of each ball and let the luminous inventory account for the part `s^lum_u` of its modular contrast `s_u`. Then

`|G_uu − Λ − (2π/η)T^lum_uu − (s_u − s^lum_u)/(ηC_ℓ)| ≤ (e_b + ηe_a + e_s)/(ηC_ℓ)`, with `C_ℓ = 4πℓ⁴/15`.

The records that the luminous inventory omits are a source at the ordinary coupling. No separate weighing of them as a stress enters, and no hypothesis that every source couples alike. In ten directions their contrasts are the contractions of one symmetric tensor that completes the Einstein equation. Five readers, one at rest and four at Lorentz factor 2 along the directions of a tetrahedron, fix the sign and pressure of the static source; a cold contrast `j₀` gives `j₀/(2ηC_ℓ)`, and a uniform one inside radius `R` gives a probe released at exterior radius `r` the extra inward acceleration `5j₀R³/(8πηℓ⁴r²)`.

Formal statements, all compiled with no `sorry` and the standard axioms: [`SharedRecordGravity.luminous_residual_bound`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L116), [`shared_record_tensor_bound`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L205), [`shared_record_scalar_bound`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L274), [`shared_record_cold_pos`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L345), [`uniform_cold_acceleration`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/SharedRecordGravity.lean#L377), with the ten-direction bound [`QuantitativeSmallBall.small_ball_tensor_bound`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean#L175) and stationarity [`StationarityReadout.saturated_ceiling_on_fixed_volume_path`](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/Lean/ObserverPatchHolography/EinsteinBranch/StationarityReadout.lean#L40). Command: `cd Lean && lake build ObserverPatchHolography.EinsteinBranch.SharedRecordGravity`.

## What the candidate records

- A formed pair and the same pair after an unread sign randomization of one member are told apart by one joint reading of both members and their link, and by no single member, load, charge or flux record, on every strict birth of the complete Level 1 and Level 2 spheres.
- Two guards of the Level 202 slice hold a connected modular charge of `ln(2)/66 = 0.010502` nats at a reference fixed by the 132 openings that the primary repair leaves, with both load distributions, every electric increment, every charge record and every collar outcome unchanged; the reversed preparation gives `−ln(2)/66`. The preparation weights are supplied.
- On the counting form of the ceiling, `H(p) + Σp_i log d_i = log N − D(p‖p*)`, the boundary term falls by exactly that charge, so the stationarity of the whole record holds exactly on the count for the first-law contrast.

## What is open

The proper area of the ball read by an observer's ruler at fixed proper volume, against the boundary count, with one `η` fixed on ordinary matter. Ordinary gravity on this candidate needs the same premise. Light of the declared construction reads the same lengths for every preparation of the candidate's matter, so light supplies no such area there. The signed amount and radial distribution of such records through a galaxy are open; with a fitted acceleration scale the resulting deep profile predicts 115 held-out SPARC galaxies to 0.151 dex, overshoots six slowly rotating dwarfs by a median factor 2.27 and falls below six of seven KiDS-bright lensing bins.

## Proposed criterion beside the published one

*With ordinary matter and its gravitational calibration fixed, derive the excess gravitational response from the model's own independently identified source, and predict one held clock, orbit or light reading without a fitted coupling or source profile.* A particle model meets it with production, free persistence and the halo that follows; a model without a particle meets it with a measured shared source and the regional balance. The published particle test can stay as a separately named row.

## Proposed cell

⚠️ on the proposed criterion once the area premise closes; no change on the published one. *Shared records that the luminous inventory omits gravitate at the ordinary coupling wherever the regional entropy balance holds (Lean). The candidate writes them: two guards hold ln(2)/66 nats at fixed single records. Open: the ruler-read area of the balance and the galactic amount.*

## Reproduce

`python3 -I -B headline.py --mutations` in `openwave/19/` at [`15aec92c3510c9e0252173a6ce64ff041e33d3ff`](https://github.com/FloatingPragma/observer-patch-holography/tree/15aec92c3510c9e0252173a6ce64ff041e33d3ff/openwave/19) recomputes every exact number above from the deposited receipts and refuses six altered inputs. [Solution page](https://github.com/FloatingPragma/observer-patch-holography/blob/15aec92c3510c9e0252173a6ce64ff041e33d3ff/model/candidate_laws/reciprocal_seam/openwave/solutions/row_19.md) · [Beginner explanation](https://floatingpragma.ai/experiments/reciprocal-seam-row-19.html) · [Collider replay](https://ldc.floatingpragma.ai/?experiment=row-19)
