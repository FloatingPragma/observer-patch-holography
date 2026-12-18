# Generation 4: Marteen's Poincare dodecahedral twist, dynamical mass hierarchy, SU(3) hadrons, and gravity modular flux

[Research overview](../README.md) · [Law search](../law_search/README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## 4A. Testing Marteen's Poincare dodecahedral (`S^3 / I*`) antipodal `π/5`-twist

The Poincare homology 3-sphere `S^3 / I*` quotients `S^3 ≅ SU(2)` by the binary icosahedral group `2I = I*` of order `120` via a dodecahedron (dual to OPH's 12-port icosahedral cell) with opposite faces identified under a `36° = π/5` screw twist.

- **Antipodal parity on the 12-port cell:** swapping opposite ports `p ↔ opp(p)` acts as `-I_3` on the `G/4` tilt triplet (`[-1.0, -1.0, -1.0]`), `+I_5` on the 5D quadrupole (`[1.0, 1.0, 1.0, 1.0, 1.0]`), and `-I_3` on the top triplet.
- **Chiral screw comparison:** on equilateral `(2, 2, 2)` cells, our cyclic mouth commutator `C_proj = (-i/2) sum_cyc [P_{k+1}, P_k]` aligns with the chiral screw generator `i [n_cyc]_x` along the oriented mouth-triangle normal (entry spread `2.81e-02`, mean coeff `-0.004291`).
- **Direct `π/5` screw mutation (`M12a`):** adding `i sin(π/5) sum_k [u_{m_k}]_x` splits `320/320` cells with `J_CP = -0.019686` and breaks `T/CP` on all `320/320` cells, however it violates orientation-reversal conjugation (`max_parity_conj_err = 1.66`) because `sum_k [u_{m_k}]_x` is symmetric under swapping gateways `(1, 2)`. `M9` preserves exact orientation-reversal conjugation (`< 1e-15`) and lands closer to PDG (`0.65185` vs. `0.65386`).
- **Observer `0` causal-diamond waist curve (Level 3):** waist perimeter rises smoothly from `r = 2` (`12` seams) to a maximum at `r = 18` (`χ/π = 0.383`, `55` seams) and turns over symmetrically, reproducing the finite-waist horizon turnover.

## 4B. Dynamical transfer-matrix mass hierarchy on Level 3 (`1,280` cells)

Propagating across `40` independent non-backtracking walks of length `120` on the actual deposited Level 3 sphere under `M9` (`H_hand + P_m0 + P_m1 + P_m2 + C_cyc(P)`):

| Dynamical model | Effective rates `[τ, μ, e]` | Log-mass ratio | Predicted `m_μ / m_e` | Predicted Koide `Q` |
| :--- | :--- | :--- | :--- | :--- |
| `H1a` adiabatic path transfer (`1/w_f` along L3 walks) | `[0.547603, 0.601525, 0.713877]` | `0.67571` | **`247.08`** | **`0.65031`** |
| `H1b` non-commuting `3×3` QR Lyapunov transfer | `[0.56349, 0.600401, 0.699114]` | `0.72784` | `377.98` | `0.61152` |
| **PDG charged leptons (`e, μ, τ`)** | empirical target | `0.65386` | `206.77` | `0.66666` |

In the adiabatic flavor channel (`H1a`), walking across Level 3's actual `(2, 2, 2)` and `(1, 2, 3)` cells yields `r_log = 0.67571`, `m_μ / m_e = 247.08`, and Koide `Q = 0.65031` (`S_0 = 49.039`), whereas unaligned non-commuting cell mixing (`H1b`) averages the three eigenvalues closer together (`r_log = 0.72784`), isolating flavor-basis alignment along seams as the decisive open condition.

## 4C. Exact 3-cell `SU(3)` color-singlet meson vs. baryon vs. octet spectrum (`g_0 = 1.0`)

| Hadron sector (exact Gauss-law `SU(3)` on 3-cell chain) | Rest energy above kinetic floor | Ordering |
| :--- | :--- | :--- |
| Color-singlet meson (`q q̄`, `1`) | **`1.44255`** (1st excited `2.70879`) | Lightest hadron |
| Color-singlet baryon (`q q q`, `1`) | **`2.18935`** (1st excited `3.46106`) | `M_baryon / M_meson = 1.5177` |
| Color-octet non-singlet (`q q̄`, `8`) | **`2.94255`** | Confined above both singlets (`Δ = +1.5`) |

## 4D. Observer-record gravitational modular flux universality (`G2` / `G6` / `OW-26`) on zero-coordinate `D1b`

On observer `0`'s concentric graph cap (`r = 6`, `58` cells, `36` faithful modular modes) of zero-coordinate Level 2 `D1b`, scaling a localized cell-0 source weight by `1×, 2×, 3×` gives linear modular flux ratios `[1.0, 2.0, 3.0]`:

| Source weight | `ε` | `δS_A` | `δ⟨K_A⟩` | `δS_A / δ⟨K_A⟩` | Relative entropy `δ⟨K_A⟩ - δS_A` |
| :--- | :--- | :--- | :--- | :--- | :--- |
| `1×` | `1e-04` | `5.8983e-03` | `5.9035e-03` | **`0.999128`** | `5.1506e-06` (`> 0`) |
| `2×` | `2e-04` | `1.1787e-02` | `1.1807e-02` | **`0.99827`** | `2.0425e-05` (`> 0`) |
| `3×` | `3e-04` | `1.7665e-02` | `1.7710e-02` | **`0.997427`** | `4.5572e-05` (`> 0`) |

## Reproduction

```sh
python -m model.candidate_laws.reciprocal_seam_v6.research.gen4_search.run
```
