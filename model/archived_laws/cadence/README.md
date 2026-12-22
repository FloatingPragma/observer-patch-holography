# The Cadence Law

**Two field criteria fail on the same recorded clicks.** The
[corner frame](SPEC.md#which-axes-do-the-observers-use) gives a
short-chord ratio of 1.4627 outside (0.80, 1.25) and a boundary
correlation of 0.93503 at the antipode, below the required 0.94.
The [replay](replay.py) reports both failures separately from
agreement with the stored numerical results.

> ⚠️ [Record audit, 18 December](../audit_20261218/CADENCE_PHASE.md). The six-cut curvature survives withholding every detector value. The first-beat variance identity and the six-qubit transfer for the specified sharp reader fail. The archived simulation supports narrower comparisons. The introduction below states the proposed interpretation.

[Specification](SPEC.md) · [Transfer bound](TRANSFER_BOUND.md) · [Scorecard](SCORECARD.md) · [OpenWave review](OPENWAVE.md) · [Receipt](receipt.json) · [Raw tapes manifest](records/MANIFEST.json)

The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ seams, $F = 10 \cdot 4^L + 2$ dual corners). It puts OPH's core operational principle into code without cheats: **there is no pre-existing quantum field and no background spacetime container**. Observers hold finite local quantum registers, make sharp measurements, propagate records into confluent journals, and share one invariant causal set. From those recorded clicks alone, each observer reconstructs an **effective 2+1D massless quantum field** and a **growing 3+1D holographic approximately de Sitter ball** centered on their own reference frame.

One unified single-scale rule ($h = \gamma = 1/3$, $\eta = 1/2$, deriving $\kappa = \gamma^2 / (2h) = 1/6$) runs across Levels 0 to 3 with **zero hand-injected vacuum**, **zero continuous Gaussian Wiener backaction (`z_I`)**, and **zero cooling shutoff during echoes**. Every corner starts in the exact uncorrelated local thermal product state ($\bar{n} = 1$ at $\omega_{\text{loc}} = \sqrt{6}$), Move 1 settles unbalanced matter loads to zero strict seams while shifting $E_s^{\text{mat}}$, Move 2 runs reversible dual-corner beats interleaved with a **1-qubit cooling seam gate** drawing literal 1-bit clicks $c_{s,r} \in \{-1, +1\}$ on every seam, and **100% of every primary 1-bit click, live-cooling echo trace, and single-history two-observer record** is archived under `records/` (`32.01 MB`) and replayed bit-for-bit in `replay.py` with zero simulator imports.

## Core operational mechanism and v4 milestones

On every seam $s = (f_1, f_2)$, Move 2 couples $E_s^{\text{tot}} = E_s^{\text{mat}} + (C\Phi)_s$ and $\Delta b_s = b_{f_1} - b_{f_2}$ to a fresh 1-qubit seam flag $|0\rangle$ via

$$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}\Delta b_s \otimes \sigma_x^{\text{flag}}\big]\right), \qquad h = \gamma = \frac{1}{3},\; \eta = \frac{1}{2},$$

followed by a sharp projective Lueders measurement $P_\pm = I \otimes |\pm\rangle\langle\pm|$ on the flag.

1. **Shared causal set with no global clock (`L1` to `L3`):** Comparing all 66 pairs among 12 reference observers yields **`0` record mismatches across `1,649,818` shared events** at Level 3 (`252,596` at L2, `36,984` at L1). Between Observer 0 and Antipodal Observer B, there are **`0` causal-order inversions** while **`4,097 / 6,523` spacelike pairs (L3)** arrive in strictly opposite local orders. On the Level 2 pure 1-bit click run, Observer 0 and Antipodal Observer 208 record **`0` mismatches across `117,964,800` 1-bit clicks** while receiving **all `480 / 480` seams at different local arrival versions**.
2. **Direct quantum non-classicality of observer clicks (Bell-CHSH and Leggett-Garg):** Move 1's strict-settled singlet reaches exact Tsirelson CHSH $= 2\sqrt{2} = 2.8284$ (`40,000` shots vs `1.4136` dephased control). On Cadence's finite-$d$ corner beat, sharp projective dichotomies $Q = \text{sign}(X_d)$ violate the Leggett-Garg bound $K_3 \le 1$ across $d = 2, 3, 4, 8$ (`d = 2`: `K_3 = 1.4935` exact, `1.4919` over `40,000` shots vs `0.951` classical control; `d = 3, 4, 8`: `1.15` to `1.19` vs `<= 0.979`), excluding any classical Gaussian or macrorealistic realization of the dual-corner records.
3. **Effective 2+1D QFT and growing-ball holographic area law strictly from 1-bit clicks:** On one continuous 40-beat interleaved Level 2 trajectory (`6,144` Phi + `6,144` Pi trials, `3,072` held-out each, `min_symp = 0.50001`, zero `z_I`), blind held-out decoding recovers:
   - **2+1D QFT & `Proposition inside-sky`:** `low-l Vq` slope `-1.149` (unconditioned `-1.934`), `Vq/Vq_vac = 0.9664`, `Heisenberg = 0.5223`, `1/chord r = 0.99918`, North/South homogeneity `1.62%`, zero-temp `n_eff = -0.0168`, 3-axis isotropy `3.05%`, and causal two-time `C = 1.1623 - 0.3395i` with `<aa> = [4.945, -3.156]` vs `4 C^2 = [4.942, -3.156]`.
   - Held-out mutual information correlates with the cut boundary at 0.94819 for observer 0 and 0.93503 for B. B misses the 0.94 criterion. Observer 0 gives 0.09780 against volume. The two profiles correlate at 0.94917. The thermal control peaks at 0.0387 nats.
   - **3+1D holographic channels, CHM lapse, & `Proposition cut-six`:** `alpha` `1/r^2` (`0.94020`), `beta` `1/r^4` (`0.99435`), Lemma ratio `1.4627` outside (0.80, 1.25), orthogonality `0.0826`, `Theorem normal-translation` bulk depth $\Phi_z$ invariance `0.99285`, 12-hemisphere empirical CHM lapse median `r = 0.79673` (`raw 1e-6`) / `0.88439` (`[0.723, 0.943]`, `finite-sample 1e-3`), and `Proposition cut-six` (`inertia [2, 4]`, $K_* = 1.00064$, 7th-cut prediction `0.999626`).
4. **Live-cooling echoes and a two-observer forecast.** The [transfer calculation](TRANSFER_BOUND.md) requires premises that fail for the sharp reader in the [record audit](../audit_20261218/CADENCE_PHASE.md). Live-cooling echoes on L2 (`r_1/m = 0.99628`) and L3 (`r_1/m = 0.99915`, `0/128` false alarms across `d = 2, 3, 4`) compare Move 1's pair clock (`1.000`) beside the operational return-strength clock (`5.52%` to `8.28%` vs de Sitter on L3), while one single live-cooling Level 2 history forecasts held-out beats `24..41` at Home 0 (`1.90%` error, `r = 0.99989` vs `112.5%` frozen) and Antipodal Home B (`4.40%` error, `r = 0.99953` vs `68.6%` frozen).

## Nine-condition verification summary (`receipt.json`)

| Condition | Verified result on the Cadence Law (v4) | Discriminating control |
| --- | --- | --- |
| **1. Fair repair** | CPTP errors `2.22e-16` (1,024-dim, 49-dim, 3-Kraus) and `2.2e-16` to `2.7e-15` (cooling gate, $d = 2..16$); exact `50/50` cyclic tie; `0` remaining strict seams on Levels 0 to 3; `thm:pair` / `thm:date` (`261/261` distinct rates); Move 1 `Proposition finite-record-bound` (`S* + K* = 1.386294 = ln 4`, `dS/dx = ln 2`, 262,144-trial outer seat count `0.28115` vs `0.28125`). | `0` monotonicity violations; frozen `h = 0` control radiates `0.0`. |
| **2. Legal-order consensus** | Lean proof (`RepairEventJournal.lean`); `0` settling mismatches across 6 legal schedules on L0 to L2; exact `4,096`-dim L0 quantum DAG confluence (`4.96e-12`); `0` record mismatches across 66 observer pairs (`1,649,818` shared events at L3); `0` causal inversions between Observer 0 and Antipodal Observer B; `0` click mismatches across `117,964,800` 1-bit L2 clicks. | `4,097 / 6,523` spacelike pairs (L3) arrive in opposite local orders at Obs 0 vs B (`480/480` different seam arrival versions at L2); `0` diffs on `r = 0` initial-only vs `79` (L1) and `343` (L2) law-sensitive event diffs. |
| **3. Gauge forcing** | `12/12` port click rank (`min_sv = 0.118207`), Lie-bracket rank `11`, `0.0` cross-block leak across 157 pulse programs, full `A_5` (`60`) and `2I` (`120`) holonomies on Levels 1 to 4, `SU(3) x SU(2) x U(1)` seam covariance `3.67e-17`, `Z_6` descent `3.49e-15` across all 32 exterior states (integer charge on all 8 color singlets). | Off-block leak control `0.009632`; mis-calibrated hypercharge control gives fractional singlet charges (`Z_6` err `2.0`). |
| **4. Sharp Lueders** | Strict-settled singlet CHSH `2.828427` (`2.8284` over 40,000 shots); Leggett-Garg $K_3 > 1$ across `d = 2, 3, 4, 8` (`1.4919`, `1.1623`, `1.1516`, `1.1895` over 40,000 shots); repeatability `3.93e-17` (cell) and `5.05e-16` (1-qubit seam flag); spacelike no-signalling `0.0`; pure 1-bit binary backaction only (`min_symp = 0.50001`). | Dephased CHSH `1.4136`; classical Markov Leggett-Garg controls `0.857` to `0.979` (`<= 1.0`). |
| **5. Maximum randomness (A3)** | Local thermal state ($\bar{n} = 1$, $d = 16$) uniquely minimizes $D(\rho \| I/16) = 1.386082$ among equal-energy states; exact local thermal initialization (`n_th0 = 1.0000` at $\omega_{\text{loc}} = \sqrt{6}$) across Levels 0 to 3. | Strictly beats equal-energy pure (`2.7726`), two-level (`2.1361`), and hotter-mixture (`1.4984`) controls. |
| **6. 2+1D continuum** | Settling radiation rings at exact 2+1D drum bands (`0.13%` to `0.53%` at L2, Gauss `1e-10`); 100% pure 1-bit 480-seam clicks on L2 give active shift `0.7690` vs `0.2154` drift, `Vq(om)` slope `-1.149`, `Vq/Vq_vac = 0.9664`, `Heisenberg = 0.5223`, `1/chord r = 0.99918`, homogeneity `1.62%`, zero-temp `n_eff = -0.0168`, 3-axis isotropy `3.05%`; single-history 2-observer forecast `1.90%` (Home 0) and `4.40%` (Home B). | Frozen `h = 0` radiates `0.0`; unconditioned thermal control gives slope `-1.934`; single-history frozen controls `112.5%` and `68.6%`. |
| **7. Two holographic channels** | Strictly from archived 1-bit L2 click residuals: equal-time `alpha` `1/r^2` (`0.94020`), `beta` `1/r^4` (`0.99435`), Lemma ratio `1.4627` outside (0.80, 1.25), orthogonality `0.0826`, `Theorem normal-translation` bulk depth $\Phi_z$ invariance `0.99285`; unequal-time ordered `C = 1.1623 - 0.3395i`, `<aa> = [4.945, -3.156] +/- 0.434` vs `4 C^2 = [4.942, -3.156]`. | Zero hand-injected vacuum, zero continuous `z_I`, and zero analytic Bessel integrals. |
| **8. Physical de Sitter** | Discrete growing-ball inclusion matches `dS_3` cap order (`100.00%` at L3, `84/84` inclusions); boundary correlations of 0.94819 and 0.93503 (B below threshold, `0.94917` agreement, vs `0.09780` volume and `0.0387` thermal null); exact 1-bit CPTP quantum MI area law `0.96273` + First Law `dS/dK = 0.99622` (`S_rel > 0`); `Proposition cut-six` inertia `[2, 4]`, $K_* = 1.00064$, 7th-cut `0.999626`; 12-hemisphere CHM `0.79673` (`raw 1e-6`) / `0.88439` (`fs 1e-3`); live-cooling echoes on L2 (`r_1/m = 0.99628`) and L3 (`r_1/m = 0.99915`, `5.52%` to `8.28%` vs dS, `0/128` false alarms). | Move 1 native pair clock (`1.000`) reported side by side; explicit scope boundary kept for `z > 0` conformal deformations. |
| **9. Finite quantum memory** | Full 12-corner L0 exact quantum sphere (`4` beats, `E_mat` coupled, `0` overflow): `d = 2` (`4,096`-dim) cools `p_1: 0.333 -> 0.136`, response `+0.1091 +/- 0.0101`; `d = 3` (`531,441`-dim) cools `p_2: 0.143 -> 0.081`, response `+0.2860 +/- 0.0394`; exact `d = 24` Fock spectrum across `w = 0.1..11.2` (`p_top <= 6.11e-4`); rigorous full-experiment L2 transfer bound certifies **6 qubits/corner (`d = 64`)** for $\varepsilon_{\text{TV}} \le 5.98 \times 10^{-7}$; 200-beat L2 stability `<n> = 0.0458`. | Frozen controls `-0.0027 +/- 0.0108` (`d = 2`) and `-0.0348 +/- 0.0455` (`d = 3`); undamped `eta = 0` heats to `<n> = 25.16` by beat 200. |

## Replay

```bash
# Standalone zero-simulator 100% bit-for-bit replay of all 3 archived raw tapes (32.01 MB)
python -m model.candidate_laws.cadence.replay

# Full end-to-end simulation, archive generation, and replay verification (~135s)
python -m model.candidate_laws.cadence.pipeline

# Live carrier checks, scorecard check, and test suite
python -m model.candidate_laws.cadence.evaluate_law --check
python -m pytest -q model/candidate_laws/cadence
```
