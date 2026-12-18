# Variant V5: Strictly Unmodified 12-Port Icosahedral Carrier (Emergent Fullerene/Honeycomb Dirac)

[Census overview](README.md) · [Receipt](receipt.json) · [Specification](../../SPEC.md)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Small-sphere scaling across Levels 1–4

Carrier: strictly unmodified 12-port icosahedral cell (`Lambda^bullet(C^3 (+) C^2)` only, zero added `C^2_spin`, zero spin connection `Omega_xy`, zero Wilson term `r`, zero 3D embedding, and zero Yamabe solve). Fermionic hopping is the unweighted `N x N` cell adjacency matrix `A` filled to the exact closed-shell Dirac sea (`E < 0`, `N/2 - 3` occupied states).

| Level | Cells | Closed sea (`N/2-3`) | Obs-0 reach | Diameter `D` (`D/2^L`) | MM dim `d_MM` | Raw gap (`1/2^L`) | Phys gap (`R=1`) | Low positive `I_h` multiplets | `Q_m=1,2` `g`-factor |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| L1 | `80` | `37` | `80/80` | `11` (`5.5`) | `1.497` | `0.98743` | `1.89306` | `0.5251 (×4)`, `1.1849 (×8)`, `1.9172 (×4)` | `-` |
| L2 | `320` | `157` | `320/320` | `23` (`5.75`) | `1.858` | `0.4289` | `1.64455` | `0.567 (×4)`, `1.2704 (×5)`, `2.2109 (×6)` | `1.999988` |
| L3 | `1280` | `637` | `1280/1280` | `47` (`5.875`) | `1.758` | `0.23717` | `1.8188` | `0.7643 (×4)`, `1.4173 (×5)`, `2.003 (×3)` | `1.999993` |
| L4 | `5120` | `2557` | `5120/5120` | `95` (`5.9375`) | `1.758` | `0.11503` | `1.76427` | `0.7829 (×4)`, `1.4706 (×5)`, `2.2764 (×3)` | `2.0` |

## Emergent 3+1D holographic bulk channels, gravity, and spin probes

| Observable | Measured value | Control or target |
| :--- | :--- | :--- |
| Unmodified 12-port carrier (zero `C^2_spin`, `Omega_xy`, `r`, Yamabe) | `True` | Strictly unmodified OPH icosahedral hardware |
| Level 2 horizon entropy vs. perimeter (`r_area`) | `0.99154` | Volume law control `r_vol = 0.0` |
| Level 2 antipodal refocusing intensity | **`11.014×`** | Punctured `v5` control: `0.13×` |
| Level 2 gravitational modular first law (`r <= 6` cap, `1×, 2×, 3×`) | `δS/δ⟨K⟩ = 0.999148`, linearity `[1.0, 2.0, 3.0]` | Exact `1.000`, `[1, 2, 3]`, `S_rel > 0` (`True`) |
| 3+1D photon `J_0` Ward leak, `χ/k`, & Coulomb `1/r` fit (L2) | `1.00e-27`, `χ/k = [0.12594, 0.1286, 0.12546, 0.11987, 0.11588]`, **`r = 0.99962`** | Exact 4-comp Dirac `χ/k = 0.125`; 2D log control `r = 0.91509` |
| 3+1D dressed fermion `:φψ:` `k_z` continuum fit (L2) | **`r = 0.99915`** | Bare 1-fermion weight above `3 E_0`: `1.34e-08` |
| Pure-fermion 3-color baryon (`S^3`) bulk broadening (L2) | **`13.267×`** (`0.999937` above `3 E_0`) | Bare 1-fermion spike: `1.0×` |
| `OW-05` gyromagnetic ratio `g` (`Q_m = 1, 2`, L4) | **`2.0`** (L3 `1.999993`, 2 exact zero modes, spread `1.5e-17`) | Exact Dirac `g = 2.000000`, scalar `g = 0` |
| `OW-07` local honeycomb Dirac-cone Berry phase (`360°` / `720°`) | `-3.141593` rad (`P_click = 3.8e-33` / `1.0`) | Spin-1/2 exact: `-π` (`0.0` / `1.0`) |
| `OW-03` bulk staggered-mass Zitterbewegung on L3 hex patch (`109` cells, bipartite `True`) | `rel err = 0.00318` | Exact rest clock `ω_Z = 2 E_0` |
| Electroweak Meissner (`M_γ`, `M_g`, `M_W²/M_Z²`, `ρ`) | `0.0`, `0.0`, `0.625`, `1.0` | Exact `0`, `0`, `0.625`, `1.000` |
| Static `H_mouth` 3-family cells on Level 2 | `320/320` | Symmetric `λ_cyc = 0` control: `104/320` |

## Small-sphere pentagon valley-monopole trade-off vs. Level 202

On tiny spheres (`L = 1–4`), the 12 icosahedral pentagons frustrate global `A/B` sublattice 2-coloring and act as a topological `SU(2)_valley` monopole (`g_valley = 3/2`, Gonzalez–Guinea–Vozmediano). That shifts the closed-shell Dirac sea to `N/2 - 3` states and yields global `I_h` icosahedral multiplets (`×4, ×5, ×3, ×3`) with `1/R` relativistic gap (`1.764` on L4) rather than clean global `SO(3)` multiplets (`1×2, 2×4, 3×6, 4×8`). On Level 202 (`R_H = 1.67e61 l_P`), the 12 pentagons sit at cosmic horizon separations, so every local observer patch is pure bipartite honeycomb carrying an exact local 4-component Dirac fermion with zero carrier modifications. One open structural question separates `V5` from `V2`: because emergent spin-1/2 and valley chirality live across the 2-cell honeycomb unit rather than inside a single 12-port cell, coupling left-handed vs. right-handed Weyl components selectively to `SU(2)_L` requires a staggered sublattice/valley coupling.

## Emergent 3+1D holographic particle census

| 3+1D Bulk Sector | Spin | Charge `Q` | Color | Families | 3+1D Bulk | Stable on L202 | Evidence |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Photon (gamma) | `1` | `0` | `1 (singlet)` | `1` | `True` | `True` | Ward leak 1.00e-27, chi/k~0.125 (exact 4-comp 1/8), 3+1D Coulomb r=0.99962, M_gamma=2.6e-34 |
| Emergent 4-Component Dirac Leptons (e, mu, tau, nu) | `1/2 (sublattice + K/K' valleys)` | `-1, 0` | `1 (singlet)` | `3` | `True` | `True` | ZERO added C^2_spin; L4 g=2.000000 (2 exact zero modes, spread 1.5e-17), local Berry=-pi (360-deg click=3.7e-33), 3D k_z r=0.99915, 320/320 3-family cells |
| Confined Color-Singlet Baryons (p, n) | `1/2` | `+1, 0` | `1 (confined 3x3x3)` | `3` | `True` | `True` | SU(3) string sigma=0.667, raw-A 3f pure-fermion bulk broadening 13.27x (0.99994 above 3E0) |
| Electroweak Bosons (W+-, Z0) | `1` | `+-1, 0` | `1 (singlet)` | `1` | `True` | `False` | M_W^2/M_Z^2=0.62500 (exact 5/8), rho=1.00000; chiral SU(2)_L coupling requires sublattice/valley staggering |
| Composite Scalar / Higgs (sigma = :psi_bar psi:) | `0` | `0` | `1 (singlet)` | `1` | `True` | `False` | Staggered A/B sublattice pairing driven by repulsive load-evening +mu_0(n_x - n_bar)^2 on honeycomb |
| Gluons (g) & Isolated Quarks (q) | `1 / 1/2` | `0 / +-1/3, +-2/3` | `8 / 3 (confined)` | `3` | `False` | `False` | M_g=7.5e-33, linearly confined (V(d)=2d/3); zero isolated colored asymptotic states |
