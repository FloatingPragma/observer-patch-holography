# Oriented cyclic three-gateway Floquet splitting of three families

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements`.

## Protocol and controls

Deposited echosahedral spheres carry two pairwise icosahedral-distance classes of exterior gateway triples `(m_0, m_1, m_2)`: equilateral `(2, 2, 2)` triples (`216/320` cells on L2; `852/1,280` on L3) and scalene `(1, 2, 3)` triples (`104/320` on L2; `428/1,280` on L3). On cell 0's equilateral triple `(3, 1, 10)`, local gateway star Laplacians $K_0, K_1, K_2$ are tested on both the 3D `G/4` tilt band and the full 12×12 cell with identical coupling $\tau$ across all three gateways:
- **Simultaneous control:** $H_{\mathrm{sym}} = K_0 + K_1 + K_2$ (real-symmetric and $C_3$-invariant, testing `prop:cyclic`).
- **Palindromic control:** $U_{\mathrm{pal}}(\tau) = e^{-i\frac{\tau}{2}K_0} e^{-i\frac{\tau}{2}K_1} e^{-i\tau K_2} e^{-i\frac{\tau}{2}K_1} e^{-i\frac{\tau}{2}K_0}$ (T-even).
- **Oriented cyclic test:** $U_{\mathrm{cyc}}(\tau) = e^{-i\tau K_2} e^{-i\tau K_1} e^{-i\tau K_0}$.
- **Native 5-level port service check:** Repeats the same comparison on the 3×3 block of `charts.booked_generators()`.

## Measurements

- **Simultaneous control (`prop:cyclic` verification):** Strictly **2** distinct eigenvalues on the 3D tilt band (`[1.329180, 1.329180, 1.487539]` in 3×3; `[1.441330, 1.441330, 1.883280]` in full 12×12), `||Im H|| = 0.0`, and Jarlskog invariant `J_CP = 0.0`.
- **Palindromic control:** `||Im H|| = 0.0` and `J_CP = 0.0` at every $\tau$.
- **Oriented cyclic Trotter (`0 → 1 → 2`):** Splits into **3** strictly distinct eigenvalues linear in $\tau$: `[1.325552, 1.332831, 1.487514]` with `J_CP = -0.00794` at `τ = 1.40` (3×3), and `[1.443796, 1.546145, 1.899109]` with `min_gap = 0.10235` and `||Im H_12|| = 0.39389` at `τ = 0.60` (full 12×12 cell).
- **Native `booked_generators()` 3×3 block:** Complex $\mathbb{Q}(\zeta_{60})$ phases (`||Im H|| = 0.162`) yield 3 distinct eigenvalues `[0.495004, 1.057782, 1.447214]` and `J_CP = +0.018` under simultaneous coupling as well.

## Missing comparisons

- Coupling the single-cell oriented gateway splitting to propagating Dirac spinors across both `(2, 2, 2)` and `(1, 2, 3)` cells to predict quantitative lepton and quark mass ratios (`OW-10`, `OW-11`) is unclosed.
