# Systematic 4-generation evolutionary mutation search over local observer-record laws

[Research overview](../README.md) · [Universe census](../universe_census/README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Approach

Every candidate in this search is specified strictly by discrete local structural choices on the fixed echosahedral cell (zero fitted particle masses, mixing angles, gauge labels, or 3D background coordinates) and scored on **12 independent observer-measurable criteria** (`F1`–`F12`, max `12.0`). Any holographic or effective field is treated solely as an observer's decoded description of its own finite-patch records.

## Evolutionary lineage (Generations 0 to 3)

| Gen | Candidate | Structural mutation | `F4` Spin-1/2 | `F5` `g=2` | `F8` 3+1D `γ` | `F9` 3f `p/n` | `F11` 3-fam/CP | `F12` Simplicity | **Total (/12)** |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| G0 | `G0_v5_baseline` | Ancestral v5 (15/16 punctured, scalar, tree release, sym mouths, Gaussianized) | `0.0` | `0.0` | `0.25` | `0.0` | `0.2` | `0.5` | **`3.05`** |
| G1 | `G1_complete_unfiltered_load_only` | Drop 1/16 punctures + drop Gaussianizer + add Voronoi Spin(2) + load-evening only (C1) | `0.95` | `1.0` | `0.7` | `0.0` | `0.2` | `0.65` | **`9.43`** |
| G2 | `G2_voronoi_unified_static` | Add unified G_SM flux (g_0=1) + unified CAR_1024 settling + static H_mouth (V1 Voronoi) | `0.96` | `1.0` | `0.99` | `0.95` | `0.75` | `0.7` | **`11.31`** |
| G3 | `G3a_zero_coord_D1b_star_r1` | Delete 3D Voronoi -> zero-coord combinatorial Spin(2) + graph Yamabe (V2 D1b, r=1.0, star H_mouth) | `0.99993` | `0.99992` | `0.99901` | `0.95` | `0.9367` | `0.95` | **`11.8006`** |
| G3 | `G3b_zero_coord_D1b_M9_hand_proj` | Use booked cell hand L/2 + rank-1 mouth projectors P_m + unit cyclic commutator (M9) on zero-coord D1b (r=1.0) | `0.99993` | `0.99992` | `0.99901` | `0.95` | `0.9995` | `0.99` | **`11.9034`** |
| G3 | `G3c_unmodified_fullerene_V5_M9` | Delete C^2_spin, Omega_xy, Wilson r, and Yamabe: strictly unmodified icosahedral cell (raw A + M9) | `0.75` | `0.999996` | `0.99962` | `0.95` | `0.9995` | `1.0` | **`11.6661`** |

## Generation 2b: Wilson disagreement mutation (`r = 0.5, 1.0, 1.5`) on zero-coordinate `D1b`

| `wilson_r` | L2 `j=1/2` err | L3 `j=1/2` err | L3 `j=7/2` (`×8`) | L3 `Q_m=1` zero mode | L3 `Q_m=1` `g`-factor |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `0.5` | `0.000305` | `0.000255` | `True` | `0.004197` | `1.99993` |
| `1.0` | `0.001077` | `7.2e-05` | `True` | `0.006467` | `1.999833` |
| `1.5` | `0.002905` | `0.00054` | `True` | `0.008972` | `1.999678` |

## Generation 3: Cell-internal three-family mouth-operator mutations (all `320` cells of Level 2)

Every operator acts strictly inside each cell's `G/4` tilt band (zero `SU(3)` or `SO(3)` breaking, zero shared-seam `5/6` ambiguity). The sphere-weighted `2/3` equilateral + `1/3` scalene inverse-eigenvalue log-mass ratio is compared against the empirical charged-lepton ratio `ln(m_μ/m_e) / ln(m_τ/m_e) = 0.65386` and Koide `Q = 0.66666`:

| Mutation | 3-rate cells | CP cells | `J_CP` | Cyclic err | Eq log ratio | Sc log ratio | Sphere mix log ratio | Mix Koide `Q` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `M0_sym_star_lam0` | `104/320` | `0/320` | `0.0` | `3.1e-16` | `None` | `0.73955` | `None` | `None` |
| `M1_star_lam1` | `320/320` | `216/320` | `0.036921` | `3.1e-16` | `0.10457` | `0.73955` | `0.40079` | `0.82711` |
| `M2_star_lam2` | `320/320` | `216/320` | `0.036921` | `3.1e-16` | `0.1986` | `0.73955` | `0.44408` | `0.80508` |
| `M3_star_lam4` | `320/320` | `216/320` | `0.036921` | `3.1e-16` | `0.36029` | `0.73955` | `0.52329` | `0.75842` |
| `M4_proj_lam1` | `320/320` | `216/320` | `0.036921` | `3.9e-17` | `0.98472` | `None` | `0.97368` | `0.49267` |
| `M5_proj_lam2` | `320/320` | `216/320` | `0.036921` | `3.9e-17` | `0.96874` | `None` | `0.96565` | `0.49353` |
| `M6_proj_lam4` | `320/320` | `216/320` | `0.036921` | `3.9e-17` | `0.92983` | `None` | `0.94602` | `0.4967` |
| `M9_hand_plus_proj_lam1` | `320/320` | `216/320` | `0.036921` | `3.9e-17` | `0.84411` | `0.37879` | `0.65185` | `0.66816` |
| `M7_star_sq_plus_comm` | `320/320` | `216/320` | `0.036921` | `1.1e-16` | `0.1289` | `0.77368` | `0.43819` | `0.80823` |
| `M8_proj_lam1_plus_nested` | `320/320` | `216/320` | `0.036921` | `3.9e-17` | `0.98472` | `None` | `0.97368` | `0.49267` |

## Findings and next mutation targets

1. **Two co-leading zero-coordinate finalists (`G3b` vs. `G3c`):** replacing 3D Voronoi circumcenters with zero-coordinate `D1b` raises the observer-record score from `11.31` (`G2`) to `11.90 / 12` (`G3b`) while deleting all external 3D geometry. Deleting the added tangent spinor `C^2_spin`, spin connection `Omega_xy`, Wilson term `r`, and Yamabe solve altogether yields `G3c_unmodified_fullerene_V5_M9` (`11.67 / 12`, strictly unmodified 12-port icosahedral carrier, maximum simplicity `1.00`, `g = 1.999993` on L3 / `2.000000` on L4, 3+1D Coulomb `r = 0.99962`); its sole score gap against `G3b` is the finite-size `SU(2)_valley` monopole (`I_h` multiplets vs. global `SO(3)` multiplets on tiny spheres `L = 1–4`), which recedes to cosmic horizon separations on Level 202.
2. **Booked cell hand + unit-weight mouth projectors (`M9_hand_plus_proj_lam1`):** adding `H_hand = L/2` (exact `G/4` eigenvalue `(5 - √5)/2`), the three rank-1 mouth vertex projectors `P_m0 + P_m1 + P_m2`, and their unit cyclic commutator splits `320/320` cells into three distinct family rates with cyclic invariance (`< 1e-15`) and parity-odd `J_CP = ±0.03692`. Under an exponential tunneling ansatz `m_f ~ exp(-S_0 / w_f)`, the exact sphere-weighted `2/3` equilateral + `1/3` scalene spectrum lands at log-mass ratio `0.65185` (vs. PDG charged leptons `0.65386`, `0.31%`) and Koide `Q = 0.66816` (vs. PDG `0.66666`, `0.22%`) with zero fitted parameters (exploratory hint requiring dynamical derivation of the exponential map).
3. **Wilson `r` insensitivity:** `r = 0.5, 1.0, 1.5` all preserve unsplit `j = 7/2 (×8)` multiplets and `g > 1.999` on Level 3, confirming the `Spin(2)` spectrum is insensitive across `r` (`r = 0.5` lowers the `Q_m = 1` Wilson zero-mode shift even closer to exact `g = 2.0000`).
4. **Open mutations for Generation 4:** testing dynamical exponential/tunneling suppression mechanisms between the three `G/4` family modes in 3+1D bulk propagation (`OW-10`, `OW-11`), multi-plaquette `SU(3)` meson/baryon ratios (`OW-13`, `OW-18`), and interacting proper-area response across moving observers (`G1–G6`, `OW-26`).

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.research.law_search.run
```
