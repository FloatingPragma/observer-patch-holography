# Cadence Law Specification

The Cadence Law is a single-pipeline, finite-memory local repair law on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ exterior seams, and $F = 10 \cdot 4^L + 2$ dual corners of 5 or 6 cells). One unified local rule with three rational dynamical constants ($h = 1/3$, $\gamma = 1/3$, $\eta = 1/2$, deriving $\kappa = \gamma^2 / (2h) = 1/6$) unites complete load settling, gauge forcing, finite-memory quantum field cooling, sharp projective Lueders conditioning, blind observer journal decoding of 2+1D continuum fields and equal-time plus unequal-time 3+1D holographic channels, and multi-baseline operational return-strength de Sitter clocks and echoes.

Every experiment separates three questions:

- **1 · Substrate.** Which load, charge, flux, gauge-covariance, finite-memory, and journal invariants survive local repair and legal changes of schedule, and which control breaks them.
- **2a · Observer measurements and effective quantum fields.** Which preparation, detector, local clock, and control establish a 2+1D quantum field or 3+1D holographic channel strictly from recorded observer outcomes.
- **2b · Emergent consensus universe.** Which named observers, shared events, causal order, and operational clocks constrain a curved geometry without supplied coordinates or hand-injected vacua.

No hand-injected global vacuum enters the simulator. The dual-corner field starts in an uncorrelated local thermal product state ($\bar{n} = 1$, zero initial spatial correlations). Both the Layer 2 decoder (`decoder.py`) and the standalone disk replay verifier (`replay.py`) are AST-verified to have zero imports from `law.py`, `engine.py`, `spheres.py`, or any external geometry module.

## Cell and finite-memory carrier

Each cell is the booked 12-port, 30-seam icosahedral holder (`model/executable_model/carrier.py`, `model/candidate_laws/reciprocal_seam_v5/base/hand.py`), carrying 12 ports, 30 internal seams, 20 oriented faces, all 60 proper rotations of $A_5$, and a Hermitian one-stock port generator whose first excited level is a triplet.

1. **Matter register (5 qubits per cell):** The 32-dimensional five-mode CAR exterior algebra $\Lambda^*(\mathbb{C}^3 \oplus \mathbb{C}^2)$ in the $\bar{5} = (\bar{3}, 1)_{+1/3} \oplus (1, 2)_{-1/2}$ representation of $(SU(3) \times SU(2) \times U(1))/\mathbb{Z}_6$, with closed low-load primary sector $H_7 = \Lambda^0 \oplus \Lambda^1(\mathbb{C}^5) \oplus \Lambda^2(\mathbb{C}^2_{\text{weak}})$ (masks `0, 1, 2, 4, 8, 16, 24`).
2. **Dual-corner field register (finite $d$-level register per corner):** Each dual corner $f$ of ring size $\text{ring}_f \in \{5, 6\}$ and combinatorial area $A_f = \text{ring}_f / 6$ holds a finite $d$-level projected canonical register $(X_{d,f}, P_{d,f}, K_{d,f})$ at its exact local combinatorial frequency $\omega_{\text{loc}, f} = \sqrt{\text{deg}_f / A_f}$ (with $\omega_{\text{loc}} = \sqrt{6}$ on regular spheres). All local corner and seam gates are exact unitaries on $\mathbb{C}^d$ and $\mathbb{C}^d \otimes \mathbb{C}^d \otimes \mathbb{C}^2$ with zero overflow flags and zero state resets for every $d \ge 2$. See [TRANSFER_BOUND.md](TRANSFER_BOUND.md) for the certified finite-$d$ transfer bound (5 to 6 qubits/corner on Level 2).
3. **Seam flag (1 qubit per seam):** Each exterior seam $s = (f_1, f_2)$ carries a fresh 1-qubit flag initialized in $|0\rangle$ for each monitoring beat.

## Two-move local law and cooling seam gate

One beat of the Cadence Law executes two local moves across complete three-contact spheres using one unified parameter regime across Levels 0 to 3: matter tie settings ($\theta_{\text{sub}} = \pi/24$, electric phase divisor $108$ in charge thirds, physical charge unit $3$) and three rational field constants ($h = 1/3$, $\gamma = 1/3$, $\eta = 1/2$, with derived seam monitoring rate $\kappa = \gamma^2 / (2h) = 1/6$).

### Move 1 · Fair matter settling on seams

On each seam $s = (u, v)$ in topological order of the local cell-ballot DAG:

- **Strict unevenness ($|n_u - n_v| \ge 2$):** Dissipative fair one-mode CAR transfer strictly lowering $\mu = \sum_x n_x^2$ by $2(|n_u - n_v| - 1) \ge 2$, conserving total load and charge, displacing the seam electric offset $E_s^{\text{mat}} \mapsto E_s^{\text{mat}} + \Delta q_s$, and mapping $|2, 0\rangle / |0, 2\rangle$ in $H_7 \otimes H_7$ to the exact $SU(2)$ singlet $(|\uparrow, \downarrow\rangle - |\downarrow, \uparrow\rangle)/\sqrt{2}$. Strict repairs repeat until zero uneven seams remain.
- **Fair ties ($|n_u - n_v| = 1$ or unlike-charge pair):** Exact 50/50 cyclic coherent exchange ($\theta_{\text{sub}} = \pi/24$ across six symmetric micro-steps per round, electric phase $E_s^2 / 108$), natively discharging Particle Paper `thm:pair` and `thm:date`.

### Move 2 · Reversible dual-corner beat and 1-qubit cooling seam gate

Let $E_s^{\text{tot}} = E_s^{\text{mat}} + (C\Phi)_s$ be the total seam electric operator (combining Move 1's active or settled matter flux in physical charge units with the dual-corner curl $C\Phi$), and $b_f = \Pi_f / A_f$ be the conjugate magnetic variable.

1. **Symmetric reversible Strang beat ($h = 1/3 < 2/3$, `AreaWeightedFaceStep.lean`):**
   $$U_{\text{beat}} = \left(\prod_f e^{-i \frac{h}{4 A_f} \Pi_f^2}\right) \left(\prod_s e^{-i \frac{h}{2} (E_s^{\text{tot}})^2}\right) \left(\prod_f e^{-i \frac{h}{4 A_f} \Pi_f^2}\right).$$
   Every factor in the corner half-step commutes with every other corner factor, and every factor in the seam step commutes with every other seam factor. Exact cell Gauss balance $(DE)_u = q_u - q_{u,0}$ survives every interleaving with Move 1.
2. **1-qubit cooling seam gate and sharp Lueders readout:** On each seam $s = (f_1, f_2)$ in topological order of the local ballot corner-sharing DAG, couple the seam to a fresh 1-qubit flag $|0\rangle$ via
   $$U_{\text{seam}}(s) = \exp\!\left(-i\gamma\big[E_s^{\text{tot}} \otimes \sigma_y^{\text{flag}} - \tfrac{1}{2}(b_{f_1} - b_{f_2}) \otimes \sigma_x^{\text{flag}}\big]\right)$$
   with $\gamma = 1/3$ and $\eta = 1/2$, and perform a sharp projective Lueders measurement $P_\pm = I \otimes |\pm\rangle\langle\pm|$, recording the discrete click independently on each seam.
   - Disjoint seams commute identically ($[U_{\text{seam}}(s_1), U_{\text{seam}}(s_2)] = 0$), so all legal topological schedules of the corner-sharing DAG execute the exact same quantum map.
   - Because $\eta = 1/2 > 0$ acts as a local seam energy refrigerator ($L_s = \sqrt{2\kappa}(E_s + i\eta \Delta b_s)$), the unconditional occupation cools from $\bar{n} = 1$ to a bounded steady state ($\bar{n} \to 0.0364$, max $\le 0.533$) that stays cold forever with zero overflow flags, eliminating the linear heating divergence of undamped ($\eta = 0$) monitoring ($\bar{n} = 28.11$ by beat 200).
   - Conditioned on the recorded seam clicks, the exact Wiseman-Milburn Riccati fixed point purifies every non-zero mode to the 2+1D massless quantum vacuum ($V_Q(\omega) \to 1/(2\omega)$, $V_P(\omega) \to \omega/2$, symplectic eigenvalue $0.5000$).

## Confluent journals and blind air-gap decoding

Every cell records its Move 1 strict repairs, settled fluxes, and discrete seam/corner clicks at round $r$ into a versioned journal $J_i(r)$ and merges all unseen `(origin, round)` entries from its three neighbours (`Lean/Geometry/RepairEventJournal.lean`). All decoding runs inside `decoder.py` (strictly stdlib, NumPy, SciPy), and four raw undecoded observer tapes (`11.67 MB` total) are archived under `records/` with SHA-256 checksums in `records/MANIFEST.json` for standalone zero-simulator replay via `replay.py`:

1. **Topology, exact oriented curl, and discrete cap order:** Reconstructs the trivalent contact graph strictly from `first_ver == 1`, recovers all dual corners, builds the exact oriented seam-corner curl $C_{\text{inc}}$ ($D C_{\text{inc}} = 0$) from cyclic corner loops, recovers `W-BALL` rank-3 spatial axes, and tests actual discrete journal-ball inclusion `members_a.issubset(members_b)` against $dS_3$ cap hyperboloid causal order across Levels 1 to 3.
2. **Settling radiation:** Verifies load/charge conservation, exact Gauss law, law sensitivity against an alternate tie rule, and 2+1D continuum icosahedral drum modes strictly from observer 0's journal `J_0` (against zero oscillation in the frozen $h = 0$ control).
3. **Interleaved settling + cooling 2+1D QFT, equal-time and unequal-time 3+1D $(\alpha, \beta)$ channels, and 12-hemisphere empirical lapse:** On ONE continuous 36-beat Level 2 trajectory starting from an uncorrelated local thermal product state ($\bar{n} = 1$) with active Move 1 flux evolving during beats `0..2`, discrete clicks are generated independently on all 480 seams:
   - **4-bit seam clicks** locally summed around each corner (`C^T y_seam_4bit`, zero global eigenvector projection in journal writing) are propagated through `run_event_journals` to observer 0. Using a strict 50/50 train/test split, `decoder.py` measures the active-settling click shift during beats `0..2` against post-settling drift, the 2+1D vacuum mode spectrum $V_q(\omega) \propto \omega^{-1}$, empirical minimum uncertainty $\sqrt{\hat{V}_q \hat{V}_p}$, the spatial $1/\text{chord}$ propagator, equal-time composite holographic channels $\alpha = \sqrt{2}{:}r^2{:}$ ($1/\text{chord}^2$) and $\beta = \frac{4\pi}{\sqrt{3}}{:}r^4{:}$ ($1/\text{chord}^4$) with the $8\pi^2$ Lemma ratio, the two-time ordered quantum correlator $C = \text{Re } C + i\,\text{Im } C$ plus unequal-time ordered moments $\langle \alpha \alpha \rangle = 4 C^2$, $\langle \beta \beta \rangle = 128\pi^2 C^4$, and $\langle \alpha \beta \rangle = 0$ (basis-invariant over the $\ell = 1$ triplet), and the raw empirical Casini-Huerta-Myers hemisphere lapse evaluated across all 12 symmetric icosahedral pentagon hemispheres without substituting analytic $1/(2\omega)$ variances.
   - **Literal 1-bit binary clicks `{-1, +1}` on all 480 seams** (`2,048` trials, bit-packed to `records/level2_raw_480seam_1bit_tape.npz`) independently recover the active-settling click shift, 2+1D $1/\text{chord}$, and 3+1D $(\alpha, \beta)$ scaling when replayed directly from disk.
4. **Multi-baseline operational return-strength clock and triggered echoes:** On settled Level 3 with initial $(\Phi, \Pi)$ drawn directly from the exact cooled Level 3 unconditional covariance ($\bar{n} = 0.0534$, standard homodyne readout noise $\sigma = 1/\sqrt{2}$, zero ad-hoc noise), noisy 4-copy observer journals across baselines $d = 2, 3, 4$ (`records/level3_multibaseline_relays.npz`) are decoded strictly from active-minus-passive threshold crossings and local return-strength integrals (zero hardcoded logarithms), comparing equal-count round trips against the de Sitter log ratio and the flat constant-clock control (`1.0`).

## Open links and scope boundaries

1. **Clock convention and nonzero bulk depth ($z > 0$):** On a fixed screen $z = 0$, the operational return-strength clock rejects a constant-rate count clock and tracks the de Sitter log ratio across baselines $d = 2, 3, 4$, while raw comparison counts remain an admissible flat description of the same records. Distinguishing bulk conformal deformations $F = 1 + \lambda(z/m)^2$ away from $z = 0$ requires an independent physical body and clock tracked at nonzero depth.
2. **Full-sphere interacting non-Abelian dynamics:** Gauge forcing ($A_5 / 2I$, $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$ covariance, $\mathbb{Z}_6$ descent) is verified on the carrier and seam rule; dynamical multi-plaquette non-Abelian $SU(3) \times SU(2) \times U(1)$ confinement, hadron/lepton masses, and CKM/PMNS mixing are open.
3. **Dynamical gravitational backreaction and cosmology:** Regional stress conservation (`G3`), fixed-volume proper-area backreaction across ten moving observer frames (`G4` to `G6`), and unfitted cosmic acceleration (`OW-28`) are open.
