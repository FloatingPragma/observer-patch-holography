# Generation 5: Standard Model and gravity closure on the strictly unmodified minimal law (`V5-Minimal`)

[Research overview](../README.md) · [Universe census](../universe_census/README.md) · [Law search](../law_search/README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## The minimal unified repair and memory law (`V5-Minimal`)

`V5-Minimal` acts on OPH's strictly unmodified `20·4^L` federation of 12-port icosahedral cells with one 5-mode CAR exterior algebra $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ (`dim = 32` per cell, zero added $\mathbb{C}^2_{\mathrm{spin}}$, zero spin connection $\Omega_{xy}$, zero Wilson parameter $r$, zero graph Yamabe solve, zero external 3D coordinates):

1. **Halting memory write (`CAR_1024`):** Fair CAR load-evening CPTP seam write across all three exterior gateways per cell (restricting identically to `v5` on $\mathcal{H}_7 \otimes \mathcal{H}_7$), halting from uniform random starts with `0` six-schedule mismatches and `100%` observer `0` reach.
2. **Static local settled-screen repair Hamiltonian:**
   - Raw unweighted seam hopping $-\sum_{\langle x, y \rangle}(\psi_x^\dagger U_{xy} \psi_y + \mathrm{h.c.})$ (emergent 4-component Dirac fermions: honeycomb sublattice spin-1/2 $\otimes$ valleys $K, K'$);
   - Repulsive load-evening $+\mu_0 \sum_x (\hat n_x - \bar n)^2$ (dynamical chiral/staggered mass and composite scalar $\sigma$);
   - Unified $G_{\mathrm{SM}}$ seam flux and dual plaquettes $\frac{g_0^2}{2}\sum_s C_2(E_s) - \frac{1}{g_0^2}\sum_f \mathrm{Re}\,\mathrm{Tr}\,W_f$ (native $\sin^2\theta_W = 3/8$);
   - Oriented cyclic gateway structure `(0 → 1 → 2)`: inside each cell via zero-parameter `M9` ($L_{\mathrm{cell}}/2 + \sum P_{m_k} + C_{\mathrm{cyc}}(P)$ for 3 families + CP violation), and across incident gateways via $\lambda_{\mathrm{ch}}(-1)^{\hat N} T_{\mathrm{turn}}$ (isolating chiral $\mathbf{16}_L = \Lambda^{\mathrm{even}}$ at valley $K'$ and $\overline{\mathbf{16}}_R = \Lambda^{\mathrm{odd}}$ at valley $K$).

## 5A. Chiral `16_L` anomaly cancellation and oriented-gateway Weyl valley isolation

- **Unmodified `32`-dim exterior grading:** `16` even-load states ($\Lambda^{\mathrm{even}} = \mathbf{16}_L$) and `16` odd-load states ($\Lambda^{\mathrm{odd}} = \overline{\mathbf{16}}_R$) satisfy exact cancellation of all four Standard Model gauge anomalies: `Tr(Y) = 5.0e-16`, `Tr(Y^3) = 2.7e-16`, `Tr(T_3^2 Y) = 6.9e-17`, `Tr(SU3_I Y) = 5.0e-16`.
- **Global closed-sphere `T_turn` (Level 2):** Hermiticity error `0.0e+00`, gap at `λ = 0.10` equals `1.03368` vs. continuum Haldane `1.03923` (`0.5%`).
- **Chiral valley selection:** on the Haldane critical line, $\mathbf{16}_L$ has zero gap at $K'$ (`0.0`) and UV mirror gap `4.156922` at $K$, while $\overline{\mathbf{16}}_R$ has zero gap at $K$ (`0.0`) and UV mirror gap `4.156922` at $K'$. On the actual Level 3 hexagonal patch (`109` cells), the bulk gap closes from `1.06009` (Chern) and `1.30572` (staggered) down to `0.18188`.

## 5B. Real-time chiral weak decay and parity violation (`OW-09`, `OW-24`, `OW-25`)

| Coupling mode | Coincident decay prob `P(e^- + Q=0 ν̄)` | Parity asymmetry `A_PV` | Mean `⟨cos θ⟩` |
| :--- | :--- | :--- | :--- |
| `V5` chiral valley $K'$ (`P_L` only) | **`0.99564`** | **`-0.53333`** | **`-0.37778`** (Wu `-0.333`) |
| Vector-like control (`K` and `K'` equal) | `0.74064` | `-0.0` | `-0.0` |

## 5C. Real-time antimatter annihilation (`OW-08`) and charge protection (`OW-01`)

On the exact `54`-dim four-cell QED plaquette at OPH unified `g_0 = 1.0` (`e = 0.61237`):

- Neutral `e^- e^+` pair (`Q = 0`): peak annihilation to `0`-pair neutral radiation `P = 0.2392` at `t = 3.75`, conditional neutral magnetic radiation `E_rad|vac = +0.22839`, total energy drift `1.55e-15`.
- Single-charge control (`Q = -1`): `P(0-pair vacuum) = 0.0` identically by exact Gauss-law charge conservation.

## 5D. Running coupling (`OW-23`) and atomic orbital quantization (`OW-31`)

- **Non-perturbative `V5` Level 3 Uehling running (`l = 2..8`):** `α(k)/α(IR) = [1.0, 1.00238, 1.02305, 1.04224, 1.06286, 1.08363, 1.1051]` (monotonically increasing: `True`).
- **`OW-31` bound atomic orbitals in `V5` Uehling-corrected potential:** `1s = -0.55635`, `2s = -0.13187`, `2p = -0.12494` (Uehling `2s - 2p = -0.00693`), `3s = -0.05757`, `3p = -0.05553`, `3d = -0.05556`; held-out Balmer ratio `0.17504` vs. `-1/r` grid control `0.17658` (exact Hydrogen `0.18519`).
- **Level 202 1-loop RG diagnostic (`sin^2 θ_W = 3/8` UV boundary):**

| UV boundary scenario | `g_0` | `α_0^{-1}` | `α_1^{-1}(M_Z)` | `α_2^{-1}(M_Z)` | `α_3^{-1}(M_Z)` | `α_em^{-1}(M_Z)` | `sin^2 θ_W(M_Z)` |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| `frozen_g0_1_at_M_P` | `1.0` | `12.57` | `38.3` | `-7.31` | `-31.38` | `56.53` | `-0.1294` |
| `cell_deg_g0_inv_sqrt3_at_M_GUT` | `0.57735` | `37.7` | `59.25` | `21.06` | `0.91` | `119.8` | `0.1758` |
| `half_g0_05_at_L202_cell_scale` | `0.5` | `50.27` | `75.93` | `30.44` | `6.45` | `156.99` | `0.1939` |
| PDG empirical target at `M_Z` | `-` | `-` | `59.0` | `29.6` | `8.5` | `127.9` | `0.2312` |

Bare `g_0 = 1.0` at `M_P` runs `SU(2)` and `SU(3)` into confinement above `M_Z`, whereas `g_0 = 1/√3` (`1/√deg`) at `M_GUT` or `g_0 = 1/2` at Level 202 cell scale keeps `U(1)` and `SU(2)` perturbative while confining `SU(3)` near `Λ_QCD`, displaying the standard non-SUSY unification triangle.

## 5E. Hadron spectrum UV-to-IR crossover (`OW-14`, `OW-18`) and deuteron (`OW-16`)

| Regime (`g_s`, `α_em`) | `M_π0` | `M_π+` | `M_K+` | `M_K0` | `M_p` | `M_n` | `n - p` | Neutron `(center, outer)` | All 6 orderings? |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| UV bare `g_0 = 1.0` (`α_em = 1/33.5`) | `1.3907` | `1.58159` | `2.18159` | `2.15472` | `2.30171` | `2.27835` | `-0.02336` | `[0.00274, -0.00274]` | **`False`** |
| UV `g_0 = 1/√3` (`α_em = 1/100`) | `1.07888` | `1.2054` | `1.8054` | `1.86461` | `1.74815` | `1.80782` | `+0.05967` | `[0.00111, -0.00111]` | **`False`** |
| IR RG-evolved (`g_s = 1.22`, `α_em = 1/137`) | `1.53354` | `1.65736` | `2.25736` | `2.32558` | `2.47385` | `2.54317` | `+0.06931` | `[0.0006, -0.0006]` | **`True`** |

- **Deuteron (`OW-16`):** coupled `S + D` residual pion-exchange bound state gives `E_bind = -1.06773` (`bound = True`), `D`-state weight `2.894%`, and prolate quadrupole `Q_d = +0.03702` vs. zero-tensor control `0.0e+00`.

## 5F. Lorentz boost covariance and time dilation on `V5` (`OW-21`)

Invariant mass $\sqrt{E^2 - v_F^2 q^2}$ across $v/c \in [0, 0.88]$ at $M = 0.25$: `[0.25, 0.24999, 0.24992, 0.24957, 0.24865, 0.2467, 0.24312]`.

| Boost `β = v/c` | Lorentz `γ` | Measured `V5` clock rate | Exact `M / γ` | Relative error |
| :--- | :--- | :--- | :--- | :--- |
| `0.0` | `1.0` | `0.25` | `0.25` | `0.0%` |
| `0.3` | `1.04828` | `0.23848` | `0.23848` | `0.0025%` |
| `0.6` | `1.25` | `0.19984` | `0.2` | `0.0823%` |

## 5G. Emergent gravity closure on `V5` (`G3`, `G4`, `G5`, `G6`, `OW-26`, `OW-27`)

- **`G3` exact regional energy-momentum continuity (Level 2 cap `r ≤ 5`, `42` cells):** interior leak `0.0e+00`, exterior leak `0.0e+00`, energy change `dE_R = -0.02272352`, integrated seam flux `-0.02272356`, continuity residual `3.80e-08`.
- **`G4` / `G6` Equivalence Principle via real local unitary matter kicks (Level 2 cap `r ≤ 4`):** quark seam kick `dK/dE = 1.06927`, lepton seam kick `dK/dE = 1.06927` (Eötvös `η_EP = 0.0e+00`), orthogonal site-potential kick `dK/dE = 1.06833` (`0.0879%` shape spread), and linear `1× : 2× : 3×` modular scaling `[1.0, 2.0004, 3.0009]`.
- **`G5` ten-observer Einstein tensor recovery:** `10` timelike boosted frames give `rank = 10/10` (`cond = 31.845`, exact err `3.89e-16`, `N = 200,000` shot RMS `0.00548`), whereas a `6`-observer control is underdetermined (`rank = 6/10`).
- **`OW-26` / `OW-27` weak-field geodesic light bending and clock redshift from fixed-volume area deficit:**

| Impact `b` | Exact GR bending (`rad`) | Ratio `GR / Newton` | Gravitational redshift `z` |
| :--- | :--- | :--- | :--- |
| `2.0` | `0.0203` | **`2.03`** | `0.005038` |
| `4.0` | `0.010074` | **`2.0149`** | `0.002509` |
| `8.0` | `0.005018` | **`2.0074`** | `0.001252` |

## Open large-scale requirements beyond finite-patch prototypes

Every benchmark in this study uses exact diagonalization or finite-patch observer diagnostics on Levels 1–4. Closing the upstream OpenWave marks from `🚧` requires: (1) full-sphere interacting non-Abelian `SU(3)_c × SU(2)_L × U(1)_Y` evolution on the collider, (2) dynamical selection of `(μ_0, g_0, λ_ch)` without tuning `M_stag / (3√3 λ_ch)`, (3) absolute MeV mass calibration and held-out CKM/PMNS angles from full-sphere dynamics, and (4) interacting proper-area backreaction across moving physical observers.

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.research.sm_gravity_closure.run
```
