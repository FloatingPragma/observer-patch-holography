# Variant V4: Pure Discrete Two-Half-Step Spin-1/2 Quantum Walk (D4)

[Census overview](README.md) · [Receipt](receipt.json) · [Specification](../../SPEC.md)

**Questions tested:** `1 · Substrate`, `2a · Observer measurements and effective quantum fields`, `2b · Emergent consensus universe`.

## Small-sphere scaling across Levels 1–4

| Level | Cells | Walk dim `6N` | Zero modes | Lowest angle `θ_0` | Normalized low multiplets | Strict `1` seam/tick |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| L1 | `80` | `480` | `80` | `0.18488` | `1.0 (×4)`, `2.5142 (×8)`, `3.857 (×12)` | `True` |
| L2 | `320` | `1920` | `320` | `0.09484` | `1.0 (×4)`, `2.4556 (×8)`, `3.7814 (×12)` | `True` |

Pure 2-half-step unitary walk (strictly 1 seam/tick, zero edge coloring, zero 3D coordinates) reproduces exact 2nd-order spin-1/2 Bochner wave degeneracies (x4, x8, x12) with 1/2^L dispersion (ang0: 0.18488 -> 0.09484, ratio 1.949), rather than 1st-order chiral Dirac ratios (1:2:3:4).

## Emergent 3+1D holographic particle census

| 3+1D Bulk Sector | Spin | Charge `Q` | Color | Families | 3+1D Bulk | Stable on L202 | Evidence |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| Discrete Spin-1/2 Bochner-Klein-Gordon Wave | `1/2 (4-comp doubled)` | `0 / +-1` | `1` | `3` | `False` | `True` | 2-half-step unitary W = S_spin * (Grover x I_2): exact x4, x8, x12 multiplets, ratios 1 : 2.46 : 3.78 (2nd-order Bochner, requires chiral split-step coin to isolate 1st-order Dirac 1:2:3:4) |
