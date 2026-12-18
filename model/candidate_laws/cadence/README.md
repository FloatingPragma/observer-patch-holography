# The Cadence Law

[Specification](SPEC.md) · [Transfer bound](TRANSFER_BOUND.md) · [Scorecard](SCORECARD.md) · [OpenWave review](OPENWAVE.md) · [Receipt](receipt.json) · [Raw tapes manifest](records/MANIFEST.json)

The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ seams, $F = 10 \cdot 4^L + 2$ dual corners). One unified three-rational-constant field rule ($h = 1/3$, $\gamma = 1/3$, $\eta = 1/2$, deriving $\kappa = \gamma^2 / (2h) = 1/6$) runs across Levels 0 to 3 with zero hand-injected vacuum and zero disconnected toy pipelines: the dual-corner field starts in an uncorrelated local thermal product state ($\bar{n} = 1$), Move 1 settles random unbalanced matter loads to zero strict seams while shifting $E_s^{\text{mat}}$, Move 2 runs reversible dual-corner beats interleaved with a **1-qubit cooling seam gate** generating discrete clicks independently on every seam, and every geometric, quantum-field, holographic, and clock measurement is decoded strictly across an AST-verified air gap in `decoder.py` (and replayed directly from disk in `replay.py` with zero simulator imports).

## Why the 1-qubit cooling seam gate closes the finite-memory and vacuum walls

On every seam $s = (f_1, f_2)$, Move 2 couples the total seam electric operator $E_s^{\text{tot}} = E_s^{\text{mat}} + (C\Phi)_s$ and corner momentum difference $\Delta b_s = b_{f_1} - b_{f_2}$ to a fresh 1-qubit seam flag $|0\rangle$ via

$$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}\Delta b_s \otimes \sigma_x^{\text{flag}}\big]\right), \qquad \gamma = \frac{1}{3},\; \eta = \frac{1}{2},$$

followed by a sharp projective Lueders measurement $P_\pm = I \otimes |\pm\rangle\langle\pm|$ on the flag.

1. **Infinite-time finite-memory stability and certified transfer bound (5 to 6 qubits/corner):** Undamped seam monitoring ($\eta = 0$) heats the unconditional state linearly without bound ($\bar{n} = 28.11$ by beat 200 on Level 2), overflowing truncated Fock ladders. Setting $\eta = 1/2$ turns the seam flag into a local quantum energy refrigerator: unconditional occupation drops from `1.0` to `0.0364` (`max = 0.533`) and stays bounded forever, with exact CPTP completeness (`2.2e-16` to `2.7e-15`) and zero overflow flags or resets for every finite $d \ge 2$. After 16 cooling beats on a physical mode, the finite-$d$ response converges exponentially to $d \to \infty$ (`9.58e-4` at 3 qubits $d = 8$, `1.82e-4` at 4 qubits $d = 16$, `4.65e-6` at $d = 24$), certifying via union bound that 5 to 6 qubits per dual corner bound total trace error below $10^{-3}$ across all 25,728 local gates of Level 2 ([TRANSFER_BOUND.md](TRANSFER_BOUND.md)).
2. **Dynamical 2+1D quantum vacuum and 3+1D holographic channels from actual 480-seam discrete clicks:** Starting from an uncorrelated local thermal product state ($\bar{n} = 1$) on one continuous interleaved Move 1 + Move 2 Level 2 trajectory (`||E_mat||: 0 -> 7.74 -> 7.97` during beats `0..2`), discrete seam clicks on all 480 seams show a `7.6x` active-settling shift (`0.8212` vs `0.1087` post-settling drift). Conditioned strictly on held-out clicks in observer 0's journal (50/50 split, zero simulator parameters), 4-bit seam clicks (summed locally around each corner) purify to the 2+1D vacuum (`low-l Vq` slope `-0.980` vs `-1.000`, `Vq/Vq_vac = 0.9756`, `Vp/Vp_vac = 1.0601`, Heisenberg `0.5088`, `1/chord` `r = 0.99966`), equal-time 3+1D bulk channels (`alpha` `1/r^2` `r = 0.92537`, `beta` `1/r^4` `r = 0.97411`, Lemma ratio `0.9655` vs `1.0`, orthogonality `0.0403`), and unequal-time ordered channels (`C = 1.0011 - 0.3273i`, `<aa> = [3.779, -2.621] +/- 0.258` vs `4 C^2 = [3.580, -2.621]`, `<ab>` consistent with `0`). Literal 1-bit binary clicks `{-1, +1}` on all 480 seams (`records/level2_raw_480seam_1bit_tape.npz`) independently recover `1/chord` `r = 0.99968`, `alpha` `0.93472`, and `beta` `0.99352`.

### Repeating the one-bit reading

The [binary decoder](decoder.py) fits a common temporal filter
to all the modes at each repeated frequency. Its inputs are
the first 1024 trials. The other 1024 give the residuals.
For a group of size $m$, sum the normal equations of the
$m$ regressions and use a ridge of $m I$. The two sums of
products are invariant when the click and target coordinates
rotate together. The residuals rotate with them. Mapping back
to corners cancels that rotation. The reported variance per
mode is the mean squared residual over the whole group.
Adjacent eigenvalues on this tape differ by less than
$10^{-12}$ within groups and more than 0.01 across groups.
The numerical grouping threshold is $10^{-10}$.

Separate filters on individual eigenvectors can change the
reading under such a rotation. On the same tape they give
short-chord ratios 1.6357 and 1.5524 in two numerical bases.
The shared fit gives 1.3670. This ratio differs from one.
The high correlation with the chord profile tests the shape
separately. The binary replay changes only this reader.

## Nine-condition verification summary (`receipt.json`)

| Condition | Verified result on the Cadence Law | Discriminating control |
| --- | --- | --- |
| **1. Fair repair** | CPTP errors `2.22e-16` (1,024-dim, 49-dim, 3-Kraus) and `2.2e-16` to `2.7e-15` (cooling gate, $d = 2..16$); exact `50/50` cyclic tie; `0` remaining strict seams on Levels 0 to 3; `thm:pair` / `thm:date` discharged (`261/261` distinct rates). | `0` monotonicity violations; frozen `h = 0` control radiates `0.0`. |
| **2. Legal-order consensus** | Lean proof (`RepairEventJournal.lean`); `0` settling mismatches across 6 legal schedules on Levels 0 to 2; exact `4,096`-dim Level 0 quantum DAG confluence (`4.96e-12`); exact asynchronous journal SHA-256 confluence with `0` causal-cone errors. | `0` diffs on `r = 0` initial-only journals vs `79` (L1) and `343` (L2) law-sensitive repair-event diffs. |
| **3. Gauge forcing** | `12/12` port click rank (`min_sv = 0.118207`), Lie-bracket rank `11`, `0.0` cross-block leak across 157 pulse programs, full `A_5` (`60`) and `2I` (`120`) holonomies on Levels 1 to 4, `SU(3) x SU(2) x U(1)` seam covariance `3.67e-17`, `Z_6` descent `3.49e-15` across all 32 exterior states (integer charge on all 8 color singlets). | Off-block leak control `0.009632`; mis-calibrated hypercharge control gives fractional singlet charges (`Z_6` err `2.0`). |
| **4. Sharp Lueders** | Strict-settled singlet CHSH `2.828427` (`2.8284` over 40,000 shots), repeatability `3.93e-17` (cell) and `5.05e-16` (1-qubit seam flag), spacelike no-signalling `0.0`, non-commuting finite corner `[X_8, P_8]` norm `7.4833`. | Classical dephased control CHSH `1.4136`. |
| **5. Maximum randomness (A3)** | Local thermal state ($\bar{n} = 1$, $d = 16$) uniquely minimizes $D(\rho \| I/16) = 1.386082$ among equal-energy states; zero global vacuum injected into sphere runs. | Strictly beats equal-energy pure (`2.7726`), two-level (`2.1361`), and hotter-mixture (`1.4984`) controls. |
| **6. 2+1D continuum** | Settling radiation rings at exact 2+1D drum bands (`0.13%` to `0.53%` at L2, Gauss `1e-10`); interleaved L2 480-seam 4-bit clicks give active shift `0.8212` vs `0.1087` drift, `Vq(om)` slope `-0.980`, `Vq/Vq_vac = 0.9756`, Heisenberg `0.5088`, `1/chord` `r = 0.99966`; literal 1-bit binary 480-seam tape gives `slope = -1.12`, `1/chord` `r = 0.99968`. | Frozen `h = 0` radiates `0.0`; unconditioned thermal control gives slope `-1.579` and higher variance. |
| **7. Two holographic channels** | Equal-time on 8,000 held-out L2 click residuals: `alpha` `1/r^2` (`0.92537`), `beta` `1/r^4` (`0.97411`), Lemma ratio `0.9655` (target `1.0`), orthogonality `0.0403`; unequal-time ordered `C = 1.0011 - 0.3273i`, `<aa> = [3.779, -2.621] +/- 0.258` vs `4 C^2 = [3.580, -2.621]`, `<bb>` and `<ab>` within `0.7 sigma` of `128 pi^2 C^4` and `0`; literal 1-bit tape gives `alpha = 0.93472`, `beta = 0.99352`. | Zero hand-injected vacuum and zero analytic Bessel integrals. |
| **8. Physical de Sitter** | Actual discrete journal-ball inclusion matches `dS_3` cap causal order (`99.21% -> 99.05% -> 100.00%` on L1 to L3, `84/84` true inclusions at L3); cooled settled L3 (`<n> = 0.0534`, `||E_mat|| = 15.10`) noisy 4-copy triggered relays across `d = 2, 3, 4` (`64/64` hits, `0/128` false alarms each) give tail `m^(-0.976)` and clock ratios matching de Sitter log predictions (`0.93%` to `8.05%` err); 12-hemisphere empirical L2 CHM lapse median `r = 0.8382` (`[0.612, 0.963]`, zero-fit RMS `0.2638`). | Rejects flat uniform-count clock (`1.0000`) at `> 90 sigma` across every baseline; explicit scope boundary kept for raw count clocks and `z > 0` conformal deformations. |
| **9. Finite quantum memory** | Full 12-corner Level 0 exact quantum sphere with Move 1 `E_mat` coupled (`0` overflow flags, `0` resets): `d = 2` (`4,096`-dim) cools `p_1: 0.333 -> 0.136`, response `+0.1091 +/- 0.0101`; `d = 3` (`531,441`-dim) cools `p_2: 0.143 -> 0.081`, response `+0.2860 +/- 0.0394` (`traj <X> = +0.2313 +/- 0.0139`) toward exact L0 `d -> inf` target `0.3273`; 16-beat cooled physical-mode error `9.58e-4` (`d = 8`) to `4.65e-6` (`d = 24`); certified L2 union-bound budget `5` to `6` qubits/corner; 200-beat L2 stability `<n> = 0.0364`. | Frozen controls `-0.0027 +/- 0.0108` (`d = 2`) and `-0.0348 +/- 0.0455` (`d = 3`); undamped `eta = 0` heats to `<n> = 28.11` by beat 200. |

## Replay

```bash
# Standalone zero-simulator disk replay of all 4 archived raw observer tapes (11.67 MB)
python -m model.candidate_laws.cadence.replay

# Full end-to-end simulation, archive generation, and replay verification (~65s)
python -m model.candidate_laws.cadence.pipeline

# Live carrier checks, scorecard check, and test suite
python -m model.candidate_laws.cadence.evaluate_law --check
python -m pytest -q model/candidate_laws/cadence
```
