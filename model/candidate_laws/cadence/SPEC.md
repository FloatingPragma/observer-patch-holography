# Cadence Law Specification

The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ exterior seams, and $F = 10 \cdot 4^L + 2$ dual corners of 5 or 6 cells). There is no pre-existing quantum field and no background spacetime container. Observers make local quantum measurements, compare records through confluent journals, and agree on one shared causal set. From those recorded outcomes alone, each observer constructs an effective 2+1D massless quantum field description and a growing 3+1D holographic approximately de Sitter ball expanding out of that observer's reference frame.

One unified single-scale rule ($h = \gamma = 1/3$, $\eta = 1/2$, deriving $\kappa = \gamma^2 / (2h) = 1/6$) with pure 1-bit sharp Lueders seam-click backaction governs every level from Level 0 to Level 3.

Every experiment separates three questions:

- **1 · Substrate.** Which load, charge, flux, gauge-covariance, finite-memory, and journal invariants survive local repair and legal changes of schedule, and which control breaks them.
- **2a · Observer measurements and effective quantum fields.** Which preparation, detector, local clock, and discriminating control establish an effective 2+1D quantum field or 3+1D holographic channel strictly from recorded observer outcomes.
- **2b · Emergent consensus universe.** Which named observers, shared causal sets, growing balls, and operational clocks constrain an approximately de Sitter geometry without a background container or hand-injected vacuum.

No hand-injected global vacuum and no continuous Gaussian Wiener click backaction enter the simulator. Every level initializes each dual corner in the exact uncorrelated local thermal product state ($\bar{n} = 1$ at $\omega_{\text{loc}} = \sqrt{6}$). Both the Layer 2 decoder (`decoder.py`) and the standalone disk replay verifier (`replay.py`) are AST-verified to have zero imports from `law.py`, `engine.py`, `spheres.py`, or any external geometry module.

## Cell and finite-memory carrier

Each cell is the booked 12-port, 30-seam icosahedral holder (`model/executable_model/carrier.py`, `model/candidate_laws/reciprocal_seam_v5/base/hand.py`), carrying 12 ports, 30 internal seams, 20 oriented faces, all 60 proper rotations of $A_5$, and a Hermitian one-stock port generator whose first excited level is a triplet.

1. **Matter register (5 qubits per cell):** The 32-dimensional five-mode CAR exterior algebra $\Lambda^*(\mathbb{C}^3 \oplus \mathbb{C}^2)$ in the $\bar{5} = (\bar{3}, 1)_{+1/3} \oplus (1, 2)_{-1/2}$ representation of $(SU(3) \times SU(2) \times U(1))/\mathbb{Z}_6$, with closed low-load primary sector $H_7 = \Lambda^0 \oplus \Lambda^1(\mathbb{C}^5) \oplus \Lambda^2(\mathbb{C}^2_{\text{weak}})$ (masks `0, 1, 2, 4, 8, 16, 24`).
2. **Dual-corner register (finite $d$-level register per corner):** Each dual corner $f$ of ring size $\text{ring}_f \in \{5, 6\}$ and combinatorial area $A_f = \text{ring}_f / 6$ holds a finite $d$-level projected canonical register $(X_{d,f}, P_{d,f}, K_{d,f})$ at its exact local combinatorial frequency $\omega_{\text{loc}, f} = \sqrt{\text{deg}_f / A_f}$ (with $\omega_{\text{loc}} = \sqrt{6}$ on regular spheres). All local corner and seam gates are exact unitaries on $\mathbb{C}^d$ and $\mathbb{C}^d \otimes \mathbb{C}^d \otimes \mathbb{C}^2$ with zero overflow flags and zero state resets for every $d \ge 2$. Sharp projective corner dichotomies $Q = \text{sign}(X_d)$ violate the Leggett-Garg inequality $K_3 \le 1$ across $d = 2, 3, 4, 8$ (up to $K_3 = 1.4935$ at $d = 2$), excluding any classical macrorealistic or classical Gaussian phase-space realization of the corner records. See [TRANSFER_BOUND.md](TRANSFER_BOUND.md) for the exact gate-by-gate displaced-thermal transfer bound certifying 6 qubits/corner ($d = 64 \Rightarrow \varepsilon_{\text{TV}} \le 5.98 \times 10^{-7}$) over all 32,160 local gates of Level 2.
3. **Seam flag (1 qubit per seam):** Each exterior seam $s = (f_1, f_2)$ carries a fresh 1-qubit flag initialized in $|0\rangle$ for each beat.

## Two-move local law and cooling seam gate

One beat of the Cadence Law executes two local moves across complete three-contact spheres using one unified parameter regime across Levels 0 to 3: matter tie settings ($\theta_{\text{sub}} = \pi/24$, electric phase divisor $108$ in charge thirds, physical charge unit $3$) and one rational field scale ($h = \gamma = 1/3$, $\eta = 1/2$, deriving $\kappa = \gamma^2 / (2h) = 1/6$).

### Move 1 · Fair matter settling on seams

On each seam $s = (u, v)$ in topological order of the local cell-ballot DAG:

- **Strict unevenness ($|n_u - n_v| \ge 2$):** Dissipative fair one-mode CAR transfer strictly lowering $\mu = \sum_x n_x^2$ by $2(|n_u - n_v| - 1) \ge 2$, conserving total load and charge, displacing the seam electric offset $E_s^{\text{mat}} \mapsto E_s^{\text{mat}} + \Delta q_s$, and mapping $|2, 0\rangle / |0, 2\rangle$ in $H_7 \otimes H_7$ to the exact $SU(2)$ singlet $(|\uparrow, \downarrow\rangle - |\downarrow, \uparrow\rangle)/\sqrt{2}$. Strict repairs repeat until zero uneven seams remain.
- **Fair ties ($|n_u - n_v| = 1$ or unlike-charge pair):** Exact 50/50 cyclic coherent exchange ($\theta_{\text{sub}} = \pi/24$ across six symmetric micro-steps per round, electric phase $E_s^2 / 108$), natively discharging Particle Paper `thm:pair` and `thm:date` and Spacetime Paper `Proposition finite-record-bound` ($p^* = (\frac12, \frac14, \frac14)$, $S^* + K^* = \ln 4$, $\dot{S} = \ln 2\,\dot{x}$).

### Move 2 · Reversible dual-corner beat and 1-qubit cooling seam gate

Let $E_s^{\text{tot}} = E_s^{\text{mat}} + (C\Phi)_s$ be the total seam electric operator (combining Move 1's active or settled matter flux in physical charge units with the dual-corner curl $C\Phi$), and $b_f = \Pi_f / A_f$ be the conjugate corner variable.

1. **Symmetric reversible Strang beat ($h = 1/3 < 2/3$, `AreaWeightedFaceStep.lean`):**
   $$U_{\text{beat}} = \left(\prod_f e^{-i \frac{h}{4 A_f} \Pi_f^2}\right) \left(\prod_s e^{-i \frac{h}{2} (E_s^{\text{tot}})^2}\right) \left(\prod_f e^{-i \frac{h}{4 A_f} \Pi_f^2}\right).$$
   Every factor in the corner half-step commutes with every other corner factor, and every factor in the seam step commutes with every other seam factor. Exact cell Gauss balance $(DE)_u = q_u - q_{u,0}$ survives every interleaving with Move 1.
2. **1-qubit cooling seam gate and pure 1-bit sharp Lueders readout:** On each seam $s = (f_1, f_2)$ in topological order of the local ballot corner-sharing DAG, couple the seam to a fresh 1-qubit flag $|0\rangle$ via
   $$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}(b_{f_1} - b_{f_2}) \otimes \sigma_x^{\text{flag}}\big]\right)$$
   with $\gamma = 1/3$ and $\eta = 1/2$, and perform a sharp projective Lueders measurement $P_\pm = I \otimes |\pm\rangle\langle\pm|$, recording one literal 1-bit click $c_{s,r} \in \{-1, +1\}$ per seam per beat.
   - Disjoint seams commute identically ($[U_{\text{seam}}(s_1), U_{\text{seam}}(s_2)] = 0$), so all legal topological schedules of the corner-sharing DAG execute the exact same quantum map.
   - On Level 2, ONLY those exact 480 binary bits $c_{s,r} \in \{-1, +1\}$ drive the CPTP state update (zero hidden continuous Gaussian Wiener noise `z_I`), preserving exact Heisenberg positivity ($\min \nu \ge 0.50001$) and exact Law of Total Variance.
   - Direct $d = 24$ Fock-space evolution of $K_\pm^{(24)}$ across the entire Level 2 spectrum $w \in [0.10, 11.2]$ confirms zero Rabi overshoot ($p_{23} \le 6.11 \times 10^{-4}$ everywhere), and 200-beat Level 2 evolution keeps unconditional occupation bounded at $\bar{n} = 0.0458$ forever (against $\bar{n} = 25.16$ heating runaway for the undamped $\eta = 0$ control).

## Confluent journals and blind air-gap decoding

Every cell records its Move 1 strict repairs, settled fluxes, and literal 1-bit seam clicks at round $r$ into a versioned journal $J_i(r)$ and merges all unseen `(origin, round)` entries from its three neighbours (`Lean/Geometry/RepairEventJournal.lean`). All decoding runs inside `decoder.py` (strictly stdlib, NumPy, SciPy), and 100% of all primary raw 1-bit clicks, live-cooling relay traces, and single-history two-observer records (`32.01 MB` across 3 files) are archived under `records/` with SHA-256 checksums in `records/MANIFEST.json` for bit-for-bit zero-simulator replay via `replay.py`:

1. **Shared causal-set consensus, topology, and growing observer balls:** Reconstructs the trivalent contact graph strictly from `first_ver == 1`, recovers all dual corners and the exact oriented curl $C_{\text{inc}}$ ($D C_{\text{inc}} = 0$), and checks all 66 pairs of 12 reference observers across Levels 1 to 3 for exact record-content consensus (`0` mismatches across up to `1,649,818` shared events at Level 3). Compares Observer 0 and Antipodal Observer B to verify `0` causal-order inversions while thousands of spacelike pairs arrive in strictly opposite local orders (ruling out any global clock or simultaneous slice). Tracks Observer 0's growing holographic ball $B_0(H)$ and verifies actual discrete journal-ball inclusion `members_a.issubset(members_b)` against $dS_3$ cap hyperboloid causal order (`100.00%`, `1,260/1,260`, `84/84` true inclusions at Level 3).
2. **Settling radiation:** Verifies load/charge conservation, exact Gauss law, law sensitivity against an alternate tie rule, and 2+1D continuum icosahedral drum modes strictly from observer 0's journal `J_0` (against zero oscillation in the frozen $h = 0$ control).
3. **Inter-observer 1-bit click consensus, effective 2+1D QFT, growing-ball holographic area law, 3+1D channels, 12-hemisphere CHM lapse, and `Proposition cut-six`:** On ONE continuous 40-beat Level 2 trajectory starting from the exact local thermal product state ($\bar{n} = 1$ at $\omega_{\text{loc}} = \sqrt{6}$) with active Move 1 flux evolving during beats `0..2`, all 6,144 Phi and 6,144 Pi trials of literal 1-bit clicks on all 480 seams enter confluent journals for BOTH Observer 0 and Antipodal Observer 208 (`0` mismatches across `117,964,800` clicks despite `480/480` different local arrival versions) and are decoded strictly on a 50/50 train/test split (`3,072` held-out trials each, zero simulator parameters). From those exact 1-bit clicks alone, `decoder.py` measures:
   - effective 2+1D QFT scaling ($V_q(\omega) \propto \omega^{-1}$, spatial $1/\text{chord}$ `0.99918`), `Proposition inside-sky` (i)-(iii), and two-time ordered $C$, $4 C^2$, $128\pi^2 C^4$, $\langle\alpha\beta\rangle = 0$;
   - equal-time 3+1D $(\alpha, \beta)$ channels, $8\pi^2$ Lemma ratio, and `Theorem normal-translation` bulk depth invariance of $\Phi_z$ (`0.99285`);
   - Held-out mutual information correlates with the cut boundary at 0.94819 for observer 0 and 0.93503 for B. B misses the 0.94 criterion. Observer 0 gives 0.09780 against volume. The two profiles correlate at 0.94917. The thermal control peaks at 0.0387 nats.
   - 12-hemisphere empirical CHM modular lapse (`0.79673` raw floor `1e-6`, `0.88439` finite-sample floor `1e-3`) and `Proposition cut-six` (`inertia = [2, 4]`, $K_* = 1.00064$, 7th-cut prediction `0.999626`).
4. **Live-cooling triggered echoes, dual clocks, and single-history two-observer forecast:** Without turning off the cooling seam gate, noisy 4-copy triggered round-trip relays run on BOTH settled Level 2 ($d = 2$) and settled Level 3 ($d = 2, 3, 4$) preserving the exact $S^2$ zero mode, comparing Move 1's uniform pair clock (`thm:date`, ratio `1.000`) beside the operational return-strength clock ($r_{1/m} = 0.99915$ at L3, `0/128` passive false alarms). On one single live-cooling Level 2 history (no ensemble averaging), a blind low-$\ell$ AR(2) fit on beats `0..23` forecasts held-out beats `24..41` at Home 0 (`1.90%` error vs `112.5%` frozen control) and Antipodal Home B (`4.40%` error vs `68.6%` frozen control).

## Which axes do the observers use?

Several modes of the same frequency can rotate into one another.
When the [decoder](decoder.py) fits a different temporal filter for
each mode, changing the axes can change the reconstructed field.
The axes also determine the directional cuts and which modes enter
a truncated sum. A solver's choice of eigenvectors has no observer
meaning on its own.

Use the common corner order of the Level 2 tape. Group adjacent
eigenvalues within $10^{-10}$. Project each corner unit vector
onto the remaining space of its group. Take the longest projection,
breaking ties in squared length within $10^{-10}$ by the first
corner. Normalize it and remove that direction. Repeating this
construction gives the same frame after an orthogonal change of
solver basis because each projection depends only on the space.
The [test](test_cadence.py) rotates and reflects every group and
repeats the complete disk comparison. This convention requires a
shared corner order. It does not imply invariance to relabelling.

Open hemispheres exclude a band of width $10^{-10}$ in the
direction cosine at the equator. For the closed cap counts round
the cosine to ten decimal places before the inclusive cut.
These are instrument choices. The [original reading](https://github.com/FloatingPragma/observer-patch-holography/blob/ffcc2590b73eaf3fc0d8cb3f7b0852180a7b5357/model/candidate_laws/cadence/receipt.json)
and [repeatable reading](receipt.json) use the same three tapes.
Only the Level 2 decoded sections and the single-history forecast
are recalculated. The original elapsed runtime belongs to the acquisition.

| Comparison | Original | Corner frame | Criterion |
| --- | ---: | ---: | --- |
| Short-chord ratio | 1.1848 | 1.4627 | Between 0.80 and 1.25 |
| Boundary correlation at 0 | 0.95024 | 0.94819 | Above 0.94 |
| Boundary correlation at B | 0.95024 | 0.93503 | Above 0.94 |
| Forecast error at 0 | 1.88% | 1.90% | Below 3% |
| Forecast error at B | 4.33% | 4.40% | Below 5% |

The short-chord and antipodal tests fail with the specified
frame. Neither comparison is established independently of
the reader. Changing the frame is a sensitivity test on one
sample. It supplies no independent sample or physical calibration.

## Open links and scope boundaries

1. **Clock convention and nonzero bulk depth ($z > 0$):** On the same live-cooling settled sphere, Move 1's uniform pair clock records equal round-trip ratios (`1.000`, flat static Einstein-sphere chart), while the operational return-strength clock tracks the de Sitter log ratio across baselines. The [six-cut audit](../audit_20261218/CADENCE_PHASE.md) recovers the geometric prediction with every detector value withheld. This leaves the physical clock and the interpretation of curvature open. Distinguishing bulk conformal deformations $F = 1 + \lambda(z/m)^2$ away from $z = 0$ requires an independent physical body and clock tracked at nonzero depth.
2. **Full-sphere interacting non-Abelian dynamics:** Gauge forcing ($A_5 / 2I$, $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$ covariance, $\mathbb{Z}_6$ descent) is verified on the carrier and seam rule; dynamical multi-plaquette non-Abelian $SU(3) \times SU(2) \times U(1)$ confinement, hadron/lepton masses, and CKM/PMNS mixing are open.
3. **Dynamical gravitational backreaction and cosmology:** Regional stress conservation (`G3`), fixed-volume proper-area backreaction across ten moving observer frames (`G4` to `G6`), and unfitted cosmic acceleration (`OW-28`) are open.
