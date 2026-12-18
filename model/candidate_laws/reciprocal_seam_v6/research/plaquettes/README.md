# Cyclic dual-face plaquettes vs. acyclic tree confinement

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements`.

## Protocol and controls

An adjacent five-cell pentagon and six-cell hexagon (`9` cells `[0, 1, 3, 16, 32, 48, 64, 66, 67]`, `10` internal seams, shared seam `(0, 6)`) are extracted directly from the deposited Level 2 sphere. Exact charge balance is enforced on every cell via the spanning-tree-plus-two-chords gauge basis `|(x_+, x_-); m_1, m_2>`:
- **5A · Pure-gauge flux radiation:** Prepares a local neutral excitation on the pentagon (`cos Φ_1`) and tracks electric energy and `cos Φ_2` transferred to the adjacent hexagon across `β ∈ [0, 6]`.
- **5B · Static inter-charge potential $V(d)$:** Compares ground-state energy and maximum single-seam electric flux `max |E_e|` across distances `d = 1, 2, 3`.
- **5C · Real-time pair separation:** Evolves an adjacent pair `(0, 6)` for `t ∈ [0, 10]` in identical physical Level-2 graph distance `D_full` across three regimes: `v5` acyclic tree control (both loop chords cut, `κ_E = 6`), Branch 1 cyclic plaquettes (`κ_E = 6` with `β = 0, 6, 15`, plus weak-coupling window `κ_E = 0.5, β = 3`), and Branch 2 global `U(1)` matter (`κ_E = 0, μ_0 ∈ {0, 3}`).

## Measurements

- **5A · Neutral flux radiation:** At `β = 0.0` (`v5` electric-only control), `peak radiated ΔE_hex = 0.0000` and `peak |Δ<cos Φ_2>| = 0.0000`. Turning on `β` produces coherent radiation into the hexagon: `ΔE_hex` rises `0.1013 (β=0.5) → 0.6992 (β=1.5) → 1.5701 (β=3.0) → 2.7091 (β=6.0)`, and `|Δ<cos Φ_2>|` reaches `0.5931`.
- **5B · Static potential and flux sharing:** At `β = 0.0`, $V(d)$ is strictly linear (`0.500, 1.000, 1.500`) with `max |E_e| = 1.00`. At `β = 5.0`, $V(d)$ turns concave (`0.391, 0.624, 0.751`) while the electric flux splits `50/50` around both arcs of the ring (`max |E_e| = 0.52`).
- **5C · Real-time pair deconfinement (physical distance `D_full`):**

| Configuration | Mean `<d>` | Peak `<d>` | Mean `P(d ≥ 3)` | Peak `P(d ≥ 3)` |
| :--- | :--- | :--- | :--- | :--- |
| `v5_acyclic_tree_kE6` (Control) | `1.137` | `1.334` | `0.0211` | `0.0493` |
| `branch1_cyclic_kE6_b0` | `1.347` | `1.612` | `0.0785` | `0.1639` |
| `branch1_cyclic_kE6_b6` | `1.467` | `1.731` | `0.1201` | `0.2319` |
| `branch1_cyclic_kE6_b15` | `1.537` | `1.806` | `0.1681` | `0.2755` |
| `branch1_weak_kE0.5_b3` | `1.843` | `2.110` | `0.2843` | `0.4684` |
| `branch2_globalU1_mu0` | `1.807` | `2.050` | `0.2641` | `0.3876` |
| `branch2_globalU1_mu3` | `1.983` | `2.238` | `0.3126` | `0.4522` |

## Missing comparisons

- Extending from two plaquettes (`U(1)`) to multi-plaquette non-Abelian `SU(3)` plus `U(1)` patches on Level 2–3 to test Polyakov confinement scale vs. Branch 2 bulk photon decoding (`OW-20`, `OW-22`, `OW-29`) is unclosed.
