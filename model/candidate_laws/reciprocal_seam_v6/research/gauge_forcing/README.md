# Gauge group forcing on reciprocal seam v6

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements`.

## Protocol and controls

To verify that `reciprocal_seam_v6`'s extensions (the $\mathrm{Spin}(2)$ tangent spinor, complete 3-contact participation, 32-dimensional exterior code $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$, and oriented `(0 → 1 → 2)` cyclic gateway steps) preserve OPH's gauge-group forcing theorem strictly at the level of observer click records and closed-loop chart transport:

1. **Observer click distinguishability:** Computes exact observer plus-outcome probabilities across all 24 traceless analyzers on all 157 booked pulse programs (`idle`, `±π/6` on all 12 ports, and 132 ordered port pairs), comparing the 5-level stock, `v6`'s 10-dimensional spinor-extended carrier under $\mathrm{Spin}(2)$ link transport, and composition with `v6`'s oriented cyclic gateway unitary $U_{\mathrm{cyc}}(\tau)$. A matched off-block mixing control (`0.05` triplet–doublet perturbation) tests sensitivity.
2. **Closed-loop holonomy on complete 3-contact spheres (Levels 1–4):** Walks all independent closed loops from observer 0 across `v6`'s complete trivalent contact graph (`80`, `320`, `1,280`, `5,120` homes) and records the returned proper icosahedral rotations (`A_5`), `2I` double-cover lifts, and unturned doublet sign flips, compared side by side with `v5`'s `15/16` enrolled subset.
3. **$\mathbb{Z}_6$ global gauge descent on all 32 exterior states:** Evaluates all six central elements of $\mathbb{Z}_6 \subset \mathrm{SU}(3) \times \mathrm{SU}(2) \times \mathrm{U}(1)$ and the electric charge of every color-singlet state across the full 32-dimensional CAR algebra $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$, contrasted with a mis-calibrated hypercharge control.

## Measurements

- **Observer clicks and algebra closure:** Rank of the 24×12 signed port-click contrast matrix is **12** (`σ_min = 0.118207`), identical across `v6`'s $\mathrm{Spin}(2)$-coupled carrier (`max diff = 1.11e-16`). Lie-bracket rank is **11**, trace form is strictly positive (`λ_min = 0.400000`), and cross-block (`triplet ↔ doublet`) click leakage is `0.0` across all 157 pulse programs and under `v6`'s oriented `(0 → 1 → 2)` cyclic gateway unitary (`click_rank = 12`, `σ_min = 0.065685`, leakage `0.0`). The `0.05` off-block control leaks immediately (`0.009632`).
- **Closed loops on Levels 1–4:** On every complete `v6` sphere (`100%` of homes reached: `80/80`, `320/320`, `1,280/1,280`, `5,120/5,120`), closed routes generate all **60** proper icosahedral rotations (`A_5`) and all **120** elements of the `2I` double cover, with unturned doublet sign flips on every level (`3` on L1, `10` on L2, `35` on L3, `135` on L4).
- **$\mathbb{Z}_6$ descent on $\Lambda^\bullet(\mathbb{C}^3 \oplus \mathbb{C}^2)$:** All six elements of $\mathbb{Z}_6$ act as $+I_{32}$ to machine precision (`max error = 4.78e-15`), and all **8** color-singlet states across all fermion-number sectors `{0:1, 1:5, 2:10, 3:10, 4:5, 5:1}` carry integer electric charge `[-1, -1, 0, 0, 0, 0, 1, 1]`. The mis-calibrated hypercharge control breaks $\mathbb{Z}_6$ (`max error = 2.0`) and produces fractional color-singlet charges `[-0.75, -0.25, 0.25, 0.75]`.

## Missing comparisons

- Dynamical selection of the $(SU(3) \times SU(2) \times U(1))/\mathbb{Z}_6$ global quotient by non-Abelian `SU(3)` plaquette fluxes on an interacting multi-plaquette sphere is unclosed.
