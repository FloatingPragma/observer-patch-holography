# The Cadence Law

[Specification](SPEC.md) · [Scorecard](SCORECARD.md) · [OpenWave review](OPENWAVE.md) · [Receipt](receipt.json)

The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ seams, $F = 10 \cdot 4^L + 2$ dual corners). It eliminates every hand-injected vacuum and disconnected toy pipeline: the dual-corner field starts in an uncorrelated local thermal product state ($\bar{n} = 1$, zero initial spatial correlations), Move 1 settles random unbalanced matter loads to zero strict seams while shifting $E_s^{\text{mat}}$, Move 2 runs reversible dual-corner beats ($h = 1/3$) interleaved with a **1-qubit cooling seam gate** ($\eta = 1/2$), and every geometric, quantum-field, holographic, and clock measurement is decoded strictly across an AST-verified air gap in `decoder.py` from versioned observer journals alone.

## Why the 1-qubit cooling seam gate closes the finite-memory and vacuum walls

On every seam $s = (f_1, f_2)$, Move 2 couples the total seam electric operator $E_s^{\text{tot}} = E_s^{\text{mat}} + (C\Phi)_s$ and corner momentum difference $\Delta b_s = b_{f_1} - b_{f_2}$ to a fresh 1-qubit seam flag $|0\rangle$ via

$$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}\Delta b_s \otimes \sigma_x^{\text{flag}}\big]\right),$$

followed by a sharp projective Lueders measurement $P_\pm = I \otimes |\pm\rangle\langle\pm|$ on the flag.

1. **Infinite-time finite-memory stability (zero overflow flags):** Undamped seam monitoring ($\eta = 0$) heats the unconditional state linearly without bound (`<n> = 14.35` by beat 200 on Level 2), overflowing truncated Fock ladders. Setting $\eta = 1/2$ turns the seam flag into a local quantum energy refrigerator: unconditional occupation drops from `1.0` to `0.0373` (`max = 0.5772`) and stays bounded forever, with exact CPTP completeness (`~4e-16`) and zero overflow flags or resets for every finite $d \ge 2$.
2. **Dynamical 2+1D quantum vacuum from uncorrelated thermal starts:** Conditioned strictly on the recorded seam clicks in observer 0's journal (using a 50/50 train/test split with zero simulator parameters), the unseen held-out residuals purify directly to the 2+1D massless quantum vacuum (`low-l Vq` power-law slope `-0.998` vs `-1.000`, `Vq/Vq_vac = 0.9943`, `Vp/Vp_vac = 1.0547`, empirical Heisenberg `0.5112`, `1/chord` correlation `0.99963`) and decode into the 3+1D holographic bulk channels $\alpha$ (`1/r^2` `r = 0.9281`), $\beta$ (`1/r^4` `r = 0.98132`), and Lemma ratio `1.0449` (target `1.0`).

## Nine-condition verification summary (`receipt.json`)

| Condition | Verified result on the Cadence Law | Discriminating control |
| --- | --- | --- |
| **1. Fair repair** | CPTP errors `2.22e-16` (1,024-dim, 49-dim, 3-Kraus) and `3.3e-16` to `1.6e-15` (cooling gate, $d = 2..16$); exact `50/50` cyclic tie; `0` remaining strict seams on Levels 0 to 3; `thm:pair` / `thm:date` discharged (`261/261` distinct rates). | `0` monotonicity violations; frozen `h = 0` control radiates `0.0`. |
| **2. Legal-order consensus** | Lean proof (`RepairEventJournal.lean`); `0` settling mismatches across 6 legal schedules on Levels 0 to 2; exact `4,096`-dim Level 0 quantum DAG confluence (`6.1e-12`); exact asynchronous journal SHA-256 confluence with `0` causal-cone errors. | `0` diffs on `r = 0` initial-only journals vs `79` (L1) and `343` (L2) law-sensitive repair-event diffs. |
| **3. Gauge forcing** | `12/12` port click rank (`min_sv = 0.118207`), Lie-bracket rank `11`, `0.0` cross-block leak across 157 pulse programs, full `A_5` (`60`) and `2I` (`120`) holonomies on Levels 1 to 4, `SU(3) x SU(2) x U(1)` seam covariance `3.67e-17`, `Z_6` descent `3.49e-15` across all 32 exterior states (integer charge on all 8 color singlets). | Off-block leak control `0.009632`; mis-calibrated hypercharge control gives fractional singlet charges (`Z_6` err `2.0`). |
| **4. Sharp Lueders** | Strict-settled singlet CHSH `2.828427` (`2.8284` over 40,000 shots), repeatability `3.93e-17` (cell) and `4.92e-16` (1-qubit seam flag), spacelike no-signalling `0.0`, non-commuting finite corner `[X_8, P_8]` norm `7.4833`. | Classical dephased control CHSH `1.4136`. |
| **5. Maximum randomness (A3)** | Local thermal state ($\bar{n} = 1$, $d = 16$) uniquely minimizes $D(\rho \| I/16) = 1.386082$ among equal-energy states; zero global vacuum injected into sphere runs. | Strictly beats equal-energy pure (`2.7726`), two-level (`2.1361`), and hotter-mixture (`1.4984`) controls. |
| **6. 2+1D continuum** | Settling radiation rings at exact 2+1D drum bands (`0.13%` to `0.53%` at L2, Gauss `1e-10`); held-out L2 click residuals from uncorrelated thermal start give `Vq(om)` slope `-0.998`, `Vq/Vq_vac = 0.9943`, Heisenberg `0.5112`, `1/chord` `r = 0.99963`, and causal two-time `Re/Im` correlator. | Frozen `h = 0` radiates `0.0`; unconditioned thermal control gives slope `-1.578` and higher variance. |
| **7. Two holographic channels** | Strictly from 8,000 held-out L2 click residuals: `alpha` matches `1/r^2` (`r = 0.9281`), `beta` matches `1/r^4` (`r = 0.98132`), Lemma ratio `<bb>/(8pi^2<aa>^2) = 1.0449` (target `1.0`), orthogonality `0.0273`. | Zero hand-injected vacuum and zero analytic Bessel integrals. |
| **8. Physical de Sitter** | Actual discrete journal-ball inclusion matches `dS_3` cap causal order (`99.21% -> 99.05% -> 100.00%` on L1 to L3, `84/84` true inclusions at L3); noisy L3 4-copy triggered relays (`64/64` hits, `0/128` false alarms) give return tail `m^(-0.978)` and operational clock ratio `0.5932 +/- 0.0031` vs de Sitter log `0.5757` (`3.03%` err) at launches `(6, 14)`; raw empirical L2 hemisphere lapse `r = 0.769` (`RMS = 0.271`). | Rejects flat uniform-count clock (`1.0000`) by `> 130 sigma`; explicit scope boundary kept for raw count clocks and `z > 0` conformal deformations. |
| **9. Finite quantum memory** | Full 12-corner Level 0 exact finite-Hilbert-space quantum sphere with zero overflow flags and zero resets: `d = 2` (1 qubit/corner, `4,096`-dim) cools `p_1: 0.333 -> 0.168`, response `+0.1201 +/- 0.0105`; `d = 3` (1 qutrit/corner, `531,441`-dim) cools `p_2: 0.143 -> 0.074`, response `+0.2364 +/- 0.0303` (`traj <X> = +0.2375 +/- 0.0122`); 1-mode error `0.005%` at 3 qubits (`d = 8`) and `0.0000%` at 4 qubits (`d = 16`); 200-beat L2 stability `<n> = 0.0373`. | Frozen controls `-0.0004 +/- 0.0119` (`d = 2`) and `-0.0059 +/- 0.0399` (`d = 3`); undamped `eta = 0` heats to `<n> = 14.35` by beat 200. |

## Replay

```bash
python -m model.candidate_laws.cadence.pipeline
python -m model.candidate_laws.cadence.evaluate_law --write
python -m model.candidate_laws.cadence.evaluate_law --check
python -m pytest -q model/candidate_laws/cadence
```
