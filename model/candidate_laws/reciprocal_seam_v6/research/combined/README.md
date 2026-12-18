# Unified static law: settling, combined pentagon, confinement, static mouth splitting, and pure-fermion 3+1D baryon decoding

[Research overview](../README.md) · [Specification](../../SPEC.md) · [Dynamics](../../dynamics.py) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Purpose

This study evaluates the unified static formulation of `reciprocal_seam_v6` implemented in [dynamics.py](../../dynamics.py) at the frozen dimensionless parameter point `r = 1.0`, `μ_0 = 1.25`, `g_0 = 1.0`, `λ_cyc = 1.0`. It tests six coupled requirements in one runnable script:

1. **Unified carrier and CPTP record writing:** isometric embedding of the primary seven-stock register $\mathcal{H}_7 = \Lambda^0(\mathbb{C}^5) \oplus \Lambda^1(\mathbb{C}^5) \oplus \Lambda^2(\mathbb{C}^2_{\mathrm{weak}})$ inside $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$ (`dim = 32`), CPTP completeness on the full `1,024`-dim two-cell exterior register, and exact load and charge conservation.
2. **Complete-sphere settling and six-schedule confluence:** halting from uniform random starts on complete three-contact Levels 1–3 (`h7` and full `exterior32`), monotone integer Lyapunov unevenness $\mu = \sum_x n_x^2$, `100%` observer `0` reach, and bit-for-bit six-schedule confluence.
3. **Combined interacting Level 2 pentagon with CPTP observer measurements:** simultaneous `Spin(2)` Wilson–Dirac fermions (`r = 1.0`), repulsive load-evening (`μ_0 = 1.25`), and compact `U(1)_em` electric and magnetic dual-plaquette gauge fields at the unified bare coupling $e = \sqrt{3/8}\,g_0 = 0.6124$ (`β_em = 8/3`), paired with local CPTP seam record-writing instruments and spacelike no-signalling tests.
4. **Three-color confinement comparison (`C1` vs. `M1` vs. `M3`):** exact `SU(3)` invariance, `q\bar q` separation potential $V(d)$ at $d = 0, 1, 2, 3$, and two-cell three-quark baryon binding relative to vacuum.
5. **Static oriented-mouth three-family census:** audit of the `5/6` shared-seam gateway slot mismatch (`es != et`) and verification of the static Hermitian cell-internal operator $H_{\mathrm{mouth}}$ (`λ_cyc = 1.0`) across all `320` cells of Level 2.
6. **Pure-fermionic 3-color spin-1/2 baryon bulk decoding:** 3+1D normal-translation spectral decoding of $\mathcal{B}_\alpha = \varepsilon_{rgb}(\psi_r^T C \psi_g)\psi_{b,\alpha}$ built strictly from `v6`'s Level 2 `Spin(2)` Wilson–Dirac propagator without any auxiliary scalar field.

## Results and controls

### 1. Unified exterior carrier and CPTP record-writing instrument

| Check | Measured value |
| :--- | :--- |
| Primary subspace masks $\mathcal{H}_7 \hookrightarrow \Lambda^\bullet(\mathbb{C}^5)$ | `[0, 1, 2, 4, 8, 16, 24]` (loads `[0, 1, 1, 1, 1, 1, 2]`, charge thirds `[0, 1, 1, 1, 0, -3, -3]`) |
| Full `1,024`-dim exterior Kraus count and CPTP error | `293` operators, max defect `2.22e-16` |
| Restricted `49`-dim primary CPTP error | `9.93e-16` |
| Superoperator difference on $\mathcal{H}_7 \otimes \mathcal{H}_7$ vs. `v5` fair write | `0.0` |
| Load and electric-charge conservation errors across all `1,024` pairs | `0` load errors, `0` charge errors |

### 2. Complete-sphere settling and six-schedule confluence (Levels 1–3)

| Level and start space | Cells (`obs 0` reach) | Lyapunov $\mu$ (`init → primary → quiet`) | Monotone violations | Extra sweeps to quiet | 6-schedule mismatches |
| :--- | :--- | :--- | :--- | :--- | :--- |
| L1 `h7` | `80` (`80/80`) | `106 → 102 → 102` | `0` | `0` | `0` |
| L1 `exterior32` | `80` (`80/80`) | `616 → 562 → 554` | `0` | `1` | `0` |
| L2 `h7` | `320` (`320/320`) | `401 → 377 → 367` | `0` | `1` | `0` |
| L2 `exterior32` | `320` (`320/320`) | `2,450 → 2,222 → 2,178` | `0` | `1` | `0` |
| L3 `h7` | `1,280` (`1,280/1,280`) | `1,662 → 1,550 → 1,486` | `0` | `1` | `0` |
| L3 `exterior32` | `1,280` (`1,280/1,280`) | `9,627 → 8,651 → 8,485` | `0` | `2` | `0` |

Every sphere halts with zero remaining `|n_x - n_y| >= 2` seams, exact total load and charge conservation, `100%` observer `0` reach (zero stranded cells), and zero mismatches across six distinct topological execution schedules (`ballot`, `asc_id`, `desc_id`, `reverse_ballot`, and two random ready-seam orders).

### 3. Combined interacting Level 2 pentagon (`1,260` states) and CPTP observer no-signalling

| Observable (`r = 1.0`, `g_0 = 1.0`, `e = 0.6124`, `β_em = 2.6667`) | Frozen `v6` (`μ_0 = 1.25`) | Control (`μ_0 = 0.0`) |
| :--- | :--- | :--- |
| Many-body gap | `2.0171` | `1.8726` |
| Load fluctuation $\langle(\hat n_x - 1)^2\rangle$ | `0.0278` | `0.0791` |
| Chiral condensate $\langle\sigma_3^2\rangle$ | `0.9722` | `0.9209` |
| Dual-face magnetic plaquette $\langle\cos\Phi_{\mathrm{em}}\rangle$ | `0.7816` | n/a |
| Local CPTP completeness error on seams `(0, 1)` and `(2, 3)` | `5.44e-15` | n/a |
| Spacelike no-signalling error on `(2, 3)` at `t = 0` | `2.78e-17` | n/a |
| Observer click contrast on seam `(0, 1)` (vacuum vs. dipole) | `0.4963` | n/a |

Under coherent evolution $e^{-i H t}$, the write-induced total variation distance at the distant seam `(2, 3)` is `0.000000` at `t = 0.00`, rising strictly causally to `0.0130` (`t = 0.25`), `0.0525` (`t = 0.50`), `0.1085` (`t = 1.00`), and `0.0877` (`t = 1.50`).

### 4. Three-color confinement comparison (`g_0 = 1.0`)

| Candidate interaction | `SU(3)` error | `q\bar q` potential $V(d)$ for $d = 0, 1, 2, 3$ | Far string tension $\sigma$ | Two-cell baryon binding $3\Delta E_{1q} - \Delta E_B$ |
| :--- | :--- | :--- | :--- | :--- |
| `C1` (load-evening only, no color term) | `0.0` | flat (`0`) | `0.0` | `-3.0949` (unbound) |
| `M1` (local color Casimir, no gauge links) | `0.0` | `[0.000, 2.667, 2.667, 2.667]` | `0.0` | `+2.4305` (local threshold only) |
| `M3` (`SU(3)` seam flux at `g_0 = 1.0`) | `0.0` | `[0.000, 0.667, 1.333, 2.000]` | `0.6667` (`r = 1.0000`) | `+0.3603` (bound and linearly confining) |

At the unified coupling `g_0 = 1.0`, the cell's $\sin^2\theta_W = 3/8$ sets the ratio of electromagnetic to color electric flux energy to `9/32 = 0.28125`, placing `U(1)_em` in the weak-coupling deconfined window while keeping `SU(3)_c` linearly confining with singlet-over-octet gap $\Delta C_2 = 3.0$.

### 5. Static oriented-mouth three-family census on Level 2 (`320` cells)

Across all `480` exterior seams of Level 2, `400/480` (`5/6`) carry unequal local gateway indices (`es != et`), ruling out an unambiguous global slot-ordered Trotter sweep. The static Hermitian cell-internal operator $H_{\mathrm{mouth}}$ (`λ_cyc = 1.0`) avoids shared-seam ordering completely:

| Check across all `320` cells of Level 2 | Measured value |
| :--- | :--- |
| Max Hermiticity error | `3.02e-16` |
| Max cyclic relabeling error `(0,1,2) → (1,2,0) → (2,0,1)` | `3.14e-16` |
| Max parity conjugation error `(0,1,2) → (0,2,1)` | `3.14e-16` |
| Cells with `3` distinct eigenvalues (symmetric `λ_cyc = 0` control) | `104 / 320` |
| Cells with `3` distinct eigenvalues (static `H_mouth`, `λ_cyc = 1.0`) | `320 / 320` |
| Cells with nonzero CP-violating commutator (`J_CP = ±0.036921` on cell 0) | `216 / 320` |

### 6. Pure-fermionic 3-color spin-1/2 baryon 3+1D bulk decoding (Level 2)

Using strictly the Level 2 `Spin(2)` Wilson–Dirac propagator at $M_{\mathrm{dyn}} = 1.0$ (`E_0 = 1.4122`, threshold `3 E_0 = 4.2365`) with zero auxiliary scalar field:

| Channel (`j = 1/2` angular projection) | Spectral participation (bins) | Weight above `3 E_0` | 3+1D normal-momentum bulk scaling |
| :--- | :--- | :--- | :--- |
| Bare 1-fermion screen mode $\psi$ (control) | `2.058` (single delta spike at `ω = 1.38`) | `3.46e-9` | None (screen-bound) |
| Pure-fermionic 3-color baryon $\varepsilon_{rgb}(\psi_r^T C \psi_g)\psi_b$ | `14.871` (`7.23×` broader) | `0.999996` | Smooth continuum above `3 E_0` (`r = 0.952` vs. $k_z^2$ in IR band) |

## Scope and open frontier

Exact dense diagonalization of the combined pentagon couples `Spin(2)` Wilson–Dirac fermions, load-evening interaction, and `U(1)_em` at `g_0 = 1.0` (`1,260` states), paired with exact two-cell and four-cell `SU(3)_c` confinement checks, all-cell Level 2 static `H_mouth` verification, and complete Level 1–3 sphere settling. Coupled non-Abelian `SU(3)_c × SU(2)_L × U(1)_Y` dynamics across all five exterior modes and three families simultaneously on an entire Level 2–4 sphere exceeds dense diagonalization and awaits tensor-network or GPU collider runs.

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.research.combined.run
```
