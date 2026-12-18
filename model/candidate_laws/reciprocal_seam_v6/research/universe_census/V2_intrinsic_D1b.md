# Variant V2: Zero-Coordinate Combinatorial Spin(2) + Intrinsic Graph Yamabe (D1b)

[Census overview](README.md) · [Receipt](receipt.json) · [Specification](../../SPEC.md)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Small-sphere scaling across Levels 1–4

| Level | Cells | Horizon `a` (`l_P`) | Obs-0 reach | Diameter `D` (`D/2^L`) | MM dim `d_MM` | Lowest `Spin(2)` Dirac multiplets | `j=1/2` err | `j=7/2` (`×8`) |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| L1 | `80` | `3.2223` | `80/80` | `11` (`5.5`) | `1.497` | `1.00833 (×2)`, `2.01116 (×4)`, `2.99944 (×6)`, `3.97399 (×8)` | `0.008326` | `True` |
| L2 | `320` | `6.4446` | `320/320` | `23` (`5.75`) | `1.858` | `1.00108 (×2)`, `2.0008 (×4)`, `2.99911 (×6)`, `3.99371 (×8)` | `0.001077` | `True` |
| L3 | `1280` | `12.8891` | `1280/1280` | `47` (`5.875`) | `1.758` | `1.00007 (×2)`, `1.99981 (×4)`, `2.99921 (×6)`, `3.99807 (×8)` | `7.2e-05` | `True` |
| L4 | `5120` | `25.7782` | `5120/5120` | `95` (`5.9375`) | `1.758` | `0.99998 (×2)`, `1.99988 (×4)`, `2.99969 (×6)`, `3.9994 (×8)` | `1.9e-05` | `True` |

## Emergent 3+1D holographic bulk channels and spin probes

| Observable | Measured value | Control or target |
| :--- | :--- | :--- |
| Uses external 3D embedding | `False` | Zero-coordinate ideal: `False` |
| Level 2 horizon entropy vs. perimeter (`r_area`) | `0.99423` | Volume law control `r_vol = 0.0` |
| Level 2 antipodal refocusing intensity | `9.073×` | Punctured `v5` control: `0.13×` |
| 3+1D photon `J_0` Ward leak & Coulomb `1/r` fit | `7.17e-29`, `r = 0.99901` | 2D log control: `r = 0.9329` |
| 3+1D dressed spin-1/2 fermion `k_z` continuum fit | `r = 0.97165` | Bare 1-fermion weight above `3 E_0`: `3.98e-09` |
| Pure-fermion 3-color spin-1/2 baryon bulk broadening | `3.513×` (`0.999999` above `3 E_0`) | Bare 1-fermion spike: `1.0×` |
| `OW-05` gyromagnetic ratio `g` (`Q_m = 1`, L3) | **`1.999833`** (zero mode `0.006467`, `n=1` `1.414197`) | Exact Dirac `g = 2.000000`, `n=1 = 1.414214`, scalar `g = 0` (`E_0^2 = 0.500096`) |
| `OW-07` `360°` / `720°` interferometric click probs (L2) | `0.0` / `1.0` | Spin-1/2 exact: `0.0` / `1.0` |
| `OW-03` Zitterbewegung clock rel. error (`M = 4`, L2) | `0.00446` | Exact rest clock `ω_Z = 2 E_0` |
| Electroweak Meissner (`M_γ`, `M_g`, `M_W²/M_Z²`, `ρ`) | `0.0`, `0.0`, `0.625`, `1.0` | Exact `0`, `0`, `0.625`, `1.000` |
| Static `H_mouth` 3-family cells on Level 2 | `320/320` | Symmetric `λ_cyc = 0` control: `104/320` |
| Connected 3-point bulk vertex preserved | `True` | Gaussianizer `e^{-i L H^3}` kills vertex up to `16,000×` |

## Horizon-fit scaling from Levels 1–4 to Level 202

For a dynamically generated bulk particle at `M / Λ_UV = 0.00734`, the de Sitter stability parameter `Q(L) = M · a(L)` scales as `2^L`:

- `L1`: `Q = 0.02111` (`a = 3.22 l_P`, larger than horizon)
- `L2`: `Q = 0.04222` (`a = 6.44 l_P`, larger than horizon)
- `L3`: `Q = 0.08443` (`a = 12.89 l_P`, larger than horizon)
- `L4`: `Q = 0.16886` (`a = 25.78 l_P`, sub-horizon entry begins near `L ~ 8`)
- `L202`: `Q = 1.09e59 (deeply stable inside Level 202 horizon)`

## Emergent 3+1D holographic particle census

| 3+1D Bulk Sector | Spin | Charge `Q` | Color | Families | 3+1D Bulk | Stable on L202 | Evidence |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Photon (gamma) | `1` | `0` | `1 (singlet)` | `1` | `True` | `True` | Ward leak 7.17e-29, 3+1D Coulomb r=0.9990, M_gamma=2.6e-34 |
| Charged Leptons (e, mu, tau) & Neutrinos (nu) | `1/2` | `-1, 0` | `1 (singlet)` | `3` | `True` | `True` | L4 j=1/2 err 0.00002, g=1.99983, 360-deg click=0.0000, 3D k_z r=0.9717, 320/320 3-family cells |
| Confined Color-Singlet Baryons (p, n) | `1/2` | `+1, 0` | `1 (confined 3x3x3)` | `3` | `True` | `True` | SU(3) string sigma=0.667 (r=1.0), 3f pure-fermion bulk broadening 3.51x (1.00000 above 3E0) |
| Electroweak Bosons (W+-, Z0) | `1` | `+-1, 0` | `1 (singlet)` | `1` | `True` | `False` | M_W^2/M_Z^2=0.62500 (exact 5/8), rho=1.00000; unstable heavy resonance decaying to light leptons/quarks |
| Composite Scalar / Higgs (sigma = :psi_bar psi:) | `0` | `0` | `1 (singlet)` | `1` | `True` | `False` | Fock chiral condensate <sigma_3^2>=0.972 on combined pentagon; massive scalar resonance decaying to fermion pairs |
| Gluons (g) & Isolated Quarks (q) | `1 / 1/2` | `0 / +-1/3, +-2/3` | `8 / 3 (confined)` | `3` | `False` | `False` | M_g=7.5e-33, linearly confined (V(d)=2d/3); zero isolated colored asymptotic states |
