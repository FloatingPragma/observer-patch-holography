# Dynamical mass generation and electroweak Meissner splitting

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements`.

## Protocol and controls

On parity-paired Dirac spinors $H_4(M) = \tau_3 \otimes H_D(0) + M (\tau_1 \otimes I_2)$, the repulsive load-evening penalty $+\mu_0(\hat n_x - \bar n)^2$ rearranges by an exact Fock identity into an attractive chiral pairing interaction $-\frac{\mu_0}{2}[(\bar\Psi\Psi)^2 + (\bar\Psi i\gamma_5\Psi)^2]$.
- **3A · Self-consistent gap equation:** Solves $1/g_{\mathrm{eff}} = (4\pi)^{-1} \sum_k (E_k^2 + M^2)^{-1/2}$ on the exact full Dirac spectra of Levels 1, 2, and 3 across couplings below and above criticality ($\mu_0 \le \mu_c$ serves as the massless symmetric control).
- **3B · Electroweak Meissner spectrum on $\mathbb{C}^3 \oplus \mathbb{C}^2$:** Evaluates the exact `l = 0` static vacuum polarization on Level 2 eigenstates for the photon (`Q = T_3 + Y`), gluon (`C_1`), `W` bosons (`T_1, T_2`), and `Z` boson (`T_3 - \sin^2\theta_W Q`) with $\sin^2\theta_W = \operatorname{Tr}(T_3^2)/\operatorname{Tr}(Q^2) = 3/8$.

## Measurements

- **3A · Critical coupling and hierarchy:** $\kappa_c = g_c / \bar a$ converges across Levels 1–3 (`1.08428 → 1.07675 → 1.06745`). For $\mu_0 \le \mu_c$, `M = 0` identically. At $(\mu_0 - \mu_c)/\mu_c = 0.005$, $M / \Lambda_{\mathrm{UV}}$ falls with sphere size (`0.02058` on L1 → `0.01315` on L2 → `0.00734` on L3), while the effective exponent climbs from `0.561` toward the 2+1D continuum Gross–Neveu value `1.0` as the sphere radius exceeds the `E_min = 1/R` Casimir gap.
- **3B · Gauge-boson Meissner masses (Level 2):**
  - Symmetric control (`M = 0`): all five gauge currents give `0.000000`.
  - Custodial broken condensate (`M = 0.5`): `photon_A = 0.000000`, `gluon_C1 = 0.000000`, `W1 = W2 = 0.012813`, `Z = 0.020501`, yielding $M_W^2 / M_Z^2 = 0.625000 = \cos^2\theta_W$ and $\rho = 1.000000$.
  - Split-doublet condensate (`m_e = 0.5, m_nu = 0.0`): `photon_A = gluon_C1 = 0.000000`, `W1 = 0.006867`, `Z = 0.010251`, yielding radiative shift $\Delta\rho = +0.0718$.

## Missing comparisons

- The gap equation is solved in the large-$N_f$ / Hartree–Fock approximation rather than exact interacting Monte Carlo or tensor-network dynamics.
- The Yukawa pattern separating quark and lepton masses is supplied as an input in 3B; deriving the fermion mass spectrum from the cell and gateway schedule is unclosed.
