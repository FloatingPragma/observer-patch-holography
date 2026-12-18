# Curved-sphere spin-1/2 Wilson–Dirac repair spectrum

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements`.

## Protocol and controls

On the deposited Level 1 through Level 4 echosahedral spheres (`80`, `320`, `1,280`, `5,120` cells), each cell carries a two-component tangent spinor coupled across all three exterior contacts by exact $\mathrm{Spin}(2)$ Voronoi parallel transport $\Omega_{xy} = S_x^\dagger U_{\mathrm{geo}}(x \leftarrow y) S_y$ and Wilson disagreement coupling $r = 1$. Two matched controls hold the sphere geometry and operator normalization fixed:
- `control_no_spin_conn`: sets $\Omega_{xy} = I_2$ to test whether spin-1/2 multiplets depend on curved-sphere spin transport.
- `spin12_v5_enrolled`: keeps $\Omega_{xy}$ intact while restricting edges to `v5`'s frozen `15/16` ballot-enrolled seam mask (giant connected component) to test whether quenched `1/16` seam punctures permit light relativistic fermions.

## Measurements

Across all `10·4^L + 2` dual faces on Levels 1–4, Gauss–Bonnet holonomy error stays below `5.51e-14` with zero $\mathbb{Z}_2$ branch-cut defects (`min cos(A_f/2) ≥ 0.988`).

| Level (`N` cells) | `j = 1/2` (×2, target `1.0`) | `j = 3/2` (×4, target `2.0`) | `j = 5/2` (×6, target `3.0`) | `j = 7/2` (×8, target `4.0`) | `control_no_spin_conn` lowest 3 | `spin12_v5_enrolled` lowest 3 |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| L1 (`80`) | `0.98876` (×2) | `1.96789` (×4) | `2.92368` (×6) | `3.74935` (×2) | `0.383, 1.225, 1.282` | `0.619, 0.720, 0.949` |
| L2 (`320`) | `0.99709` (×2) | `1.99223` (×4) | `2.98596` (×6) | `3.97706` (×8) | `0.635, 1.148, 1.417` | `0.796, 0.945, 1.186` |
| L3 (`1,280`) | `0.99927` (×2) | `1.99804` (×4) | `2.99655` (×6) | `3.99453` (×8) | `0.827, 1.092, 1.657` | `1.238, 1.390, 1.667` |
| L4 (`5,120`) | `0.99982` (×2) | `1.99951` (×4) | `2.99914` (×6) | `3.99865` (×8) | `0.878, 1.064, 1.714` | `2.173, 2.245, 2.403` |

## Conclusions and open links

- Errors against the continuum `S^2` Dirac levels `j + 1/2` decrease by `4.0×` per refinement ($O(a^2) = O(4^{-L})$), reaching `0.018%` on Level 4 with exact `2j + 1` degeneracies and zero fermion doublers.
- Both controls fail: omitting $\Omega_{xy}$ breaks every multiplet into singlets, and `v5`'s `15/16` seam punctures generate a disorder mass gap growing with refinement (`0.619 → 2.173`).
- **Missing comparison:** The test evaluates the quadratic one-particle Dirac spectrum on the fixed sphere. Embedding $\Omega_{xy}$ into a fully interacting multi-fermion seam write with dynamical gauge links is untested.
