# Consensus causal set reconstruction and curved 4D spacetime embedding

[Research index](../README.md) · [Script](run.py) · [Receipt](receipt.json)

**Questions tested:** `1 · Substrate`, `2b · Emergent consensus universe`.

## Protocol and controls

All measurements operate strictly on observer journal records on `v6`'s complete three-contact spheres without reading global state vectors:
- **Part A · Schedule confluence and oriented cyclic-slot audit (Levels 1–2):** Runs the versioned observer journal protocol across six distinct schedules (synchronous, ascending, descending, and three random asynchronous orders) and compares with a one-slot-per-tick oriented cyclic `(0 → 1 → 2)` schedule.
- **Part B · Masked consultation-order recovery (Levels 3–4):** Selects the seven-observer panel `(C, A_0, A_1, A_2, B, B^-, B^+)` where `B` is the nearest `k = 3` observer (all three neighbors of `C` save one count toward `B`: `d_CB = 35` on L3, `67` on L4), plus the `FourReadings.lean` Hahn–Banach witnesses `X` and `Y`. Withholds all direct reports among the seven observers and reconstructs all 42 directed thresholds purely from retained exterior count-1 entries.
- **Part C1 · Local curved 4D vs. flat embedding (Levels 3–4):** Tests exact faithful causal-order embedding of the seven observer chains plus `X` into flat `2+1D`, flat `3+1D`, curved `2+1D` ($\mathbb{R} \times S^2$), and curved `3+1D` ($\mathbb{R} \times S^3$ / global $dS_4$).
- **Part C2 · Global 15-observer closed-sphere embedding (Levels 3–4):** Embeds the consensus threshold matrix of 12 pentagonal centers plus `C`'s three neighbors across flat and positively curved spacetimes.

## Measurements

- **Part A · Exact schedule confluence:** On Levels 1 (`80` cells) and 2 (`320` cells), all six schedules produce identical `journal_sha256` digests (`0` mismatches across all `N²` entries; `max_receipt_shell_error = 0`). Under the oriented cyclic one-slot-per-tick schedule (`0 → 1 → 2`), first-receipt ticks correlate with isotropic graph distance at `r = 0.9657` (L1) and `r = 0.9805` (L2).
- **Part B · Masked consultation order and Hahn–Banach 4D lower bound:**
  - Level 3: **42/42** directed thresholds recovered, **7/7** withheld `X` counts recovered via midpoint pair `[800, 1091]`, Hahn–Banach norm-dimension margin `2 g_X + g_Y - D = +52 > 0` (proving ambient dimension `≥ 4` in any real normed space).
  - Level 4: **42/42** directed thresholds recovered, **7/7** withheld `X` counts recovered via midpoint pair `[3200, 4355]`, Hahn–Banach norm-dimension margin `+116 > 0` (proving ambient dimension `≥ 4`).
- **Part C1 · Curved 4D vs. flat causal-order embedding:**
  - Both flat `2+1D` (`margin = -0.237` on L3, `-0.248` on L4) and flat `3+1D` (`margin = -0.242` on L3, `-0.250` on L4) fail to embed the `k = 3` consensus causal set, because geodesics from `C` through `A_0` (via `X`) and through `A_1, A_2` reconverge at `B` past the sphere equator.
  - Positively curved 4D spacetime ($\mathbb{R} \times S^3$ / global $dS_4$) admits an exact faithful causal embedding with **zero causal-order violations** (`margin = +0.047` on L3 and `+0.046` on L4). Pure closed-sphere graph hops also embed in $\mathbb{R} \times S^2$; forcing the full `3+1D` bulk dimension requires combining the causal set with the Hahn–Banach norm theorem (`+52`, `+116`), the 3+1D bulk depth `z` decoding ([continuum_records](../continuum_records/README.md)), and the rank-3 return-pair de Sitter metric ([desitter_observer](../desitter_observer/README.md)).
- **Part C2 · Global 15-observer closed-sphere RMS residuals:**
  - Level 3: `2+1D flat = 0.2645`, `3+1D flat = 0.1350`, `3+1D curved (S^3 / dS_4) = 0.02765` (`R = 14.95`, `5×` lower than flat 4D).
  - Level 4: `2+1D flat = 0.2687`, `3+1D flat = 0.1423`, `3+1D curved (S^3 / dS_4) = 0.02891` (`R = 30.38`, exact `2×` scaling of curvature radius `R` with mesh refinement).

## Missing comparisons

- Confluence of non-commuting oriented cyclic quantum unitaries (`U_cyc` + cyclic plaquettes) across arbitrary asynchronous schedules beyond classical journal reads is unclosed (`FT-CONFLUENCE`).
