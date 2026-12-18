# Holographic reconstruction of an approximate de Sitter universe by an observer

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `2a · Observer measurements`, `2b · Emergent consensus universe`.

## Protocol and controls

In OPH there is no observer-independent spacetime and no objective global quantum field theory on a fixed background. Spacetime and effective quantum fields are per-observer reconstructions built from each observer's own local records; separate observers agree strictly on the overlap of the records they can compare. Each observer therefore reconstructs its own approximate 3+1D de Sitter static patch bounded by its own horizon, rather than sampling a single pre-existing background manifold.

Four observer-record experiments test this per-observer reconstruction on `reciprocal_seam_v6` without external coordinates:

- **Part A · Inside-out 3D ball reconstruction (Levels 1–4):** Audits all trivalent centers on `v6`'s complete spheres for `k = 3` origins requiring three independent spatial directions, and tests `InsideOut.lean` four-coordinate exact inversion and nested observer balls $\rho(v) \le t_a$ across seven observers on Levels 3 and 4.
- **Part B · Observer return-pair static-patch de Sitter metric:** Mirrors `v5`'s `returnpair` protocol on `v6`'s booked weak-doublet generators and `Spin(2)` reference. From only click return probabilities $c_{ij}, d_i$ (exact and `N = 200,000` finite-shot Bernoulli draws) and Poisson written-clock no-tick counts $q(t)$, builds the 21×21 interval matrix $Z_{ij}(t) = 1 - 8 c_{ij} + \sqrt{d_i d_j}(q + 1/q)$ and checks spatial rank, `(-, +, +, +, +)` ambient de Sitter signature, and 120 held-out pair predictions against 2D planar and decohered controls.
- **Part C · Horizon entropy area law and entanglement first law (Level 3):** Uses only observer `0`'s two-point fermion correlation records $C_{xy} = \langle \psi_x^\dagger \psi_y \rangle$ restricted to spherical caps $A(\theta)$ of `v6`'s Dirac vacuum to compute Peschel entanglement entropy $S_A(\theta)$ versus horizon perimeter $L(\theta) = 2\pi\sin\theta$ (contrasted with a volume-law thermal control), plus the modular first law $\delta S_A / \delta\langle K_A \rangle$ and relative entropy $S(\rho_A \| \sigma_A) = \delta\langle K_A \rangle - \delta S_A$ under weak local matter perturbations.
- **Part D · Receipt-count clock convexity audit (Level 4):** Applies `v5`'s convex return-map chord bound $F(M) \le U + (V - U) M / L$ to raw cumulative home-report counts.

## Measurements

- **Part A · Inside-out reconstruction:** `100%` of sampled trivalent centers on Levels 1–4 (`80`, `320`, `1,280`, `5,120` cells) have `k = 3` origins forcing three spatial axes. On the eligible seven-observer integer-step overlap, inside-out inversion and nested ball bounds succeed on **256/256** (`1.0000`) origins on Level 3 and **1,008/1,008** (`1.0000`) origins on Level 4.
- **Part B · Return-pair 3+1D de Sitter static patch:**
  - Exact `v6` click table: 3-anchor spatial eigenvalues `[0.1249, 0.4085, 0.8556]` (`rank = 3`, held-out error `0.0000`); 5-anchor de Sitter ambient eigenvalues `[-0.1538, 0.1179, 0.1384, 0.8205, 4.0770]` (**exact `(1 neg, 4 pos)` 3+1D de Sitter hyperboloid**, `max_120pair_err = 0.0000`, `153` spacelike and `57` timelike intervals); horizon control lapse `s_H = 0.0000`.
  - Finite-shot `N = 200,000` clicks: preserves `spatial_rank = 3` and `(1 neg, 4 pos)` 3+1D de Sitter signature (`max_120pair_err = 0.0262`, exact `153 / 57` causal split).
  - Controls: the 2D planar control collapses the third spatial eigenvalue to `0.0000`, and the decohered control blows up the 120-pair prediction error `36×` to `0.9367`.
- **Part C · Horizon perimeter area law and entanglement first law (Level 3):**
  - Vacuum entanglement entropy correlates with cosmological horizon perimeter $2\pi\sin\theta$ at **`r = 0.9954`** (`η = 1.982`, `corr` with cap volume `= 0.0000`), peaks at the exact equator $\theta = \pi/2 = 1.5708\text{ rad}$, and obeys exact hemisphere purity $S_A(\theta) = S_A(\pi - \theta)$ (`max diff = 0.00000000`). The thermal volume-law control gives `corr` with perimeter `= 0.0000` and `corr` with volume `= 1.0000`.
  - Under BLAS-invariant local horizon excitations of probability `ε` projected onto the faithful entangled modular band, $\delta S_A / \delta\langle K_A \rangle$ approaches `1.0` monotonically (`0.579` at `ε=0.15` → `0.764` at `ε=0.05` → `0.916` at `ε=0.01` → `0.987` at `ε=0.001` → `0.9986` at `ε=0.0001`), with strictly positive relative entropy $\delta\langle K_A \rangle - \delta S_A > 0$ at every finite `ε`.
- **Part D · Receipt-count clock audit (Level 4):** Raw cumulative report counts fail the accelerating chord inequality (`T_actual = 3,288 > bound = 2,640.74`), confirming that just as in `v5`, physical cosmic acceleration requires an independent clock calibration beyond raw report counts.

## Missing comparisons

- Connecting Part C's vacuum modular first law directly to proper-area backreaction at fixed proper volume under interacting `v6` dynamics (`G2`, `G4`) and calibrating physical acceleration across separated moving observers (`G5`, `OW-28`) are unclosed.
