# Phase Ledger Law Specification

The Phase Ledger Law is a standalone executable OPH candidate on complete three-contact echosahedral spheres ($N = 20 \cdot 4^L$ cells, $30 \cdot 4^L$ exterior seams, and $F = 10 \cdot 4^L + 2$ dual corners of 5 or 6 cells). One local repair law discharges the carrier, consensus, gauge-forcing, screen-field, particle-coherence, and holographic-decoding premises across the OPH theorem stack inside one connected pipeline.

Every claim separates three questions:

- **1 · Substrate.** Which load, charge, flux, gauge-covariance, and journal invariants survive local repair and changes of schedule, and which control breaks them.
- **2a · Observer measurements and effective quantum fields.** Which preparation, detector, local clock, and discriminating control establish a 2+1D quantum field or 3+1D holographic channel from observer records.
- **2b · Emergent consensus universe.** Which named observers, shared events, causal order, and intrinsic rulers constrain a curved 3+1D geometry without supplied coordinates or calibrations.

No separate Phase-2 Hamiltonian, no Voronoi circumcenter embedding, no added tangent spinor bundle, no Spin(2) spin connection, no Wilson parameter, and no quenched seam punctures enter the law.

## Cell and exterior carrier

Each cell is the booked 12-port, 30-seam icosahedral holder (`model/executable_model/carrier.py`, `model/candidate_laws/reciprocal_seam_v5/base/hand.py`), satisfying all A1 boundary packet requirements (`Lean/ObserverPatchHolography/CoreAxioms.lean`): 12 ports, 30 seams, 20 coherently oriented triangular faces, all 60 proper rotations of $A_5$, and a Hermitian local port generator whose first gap above the ground level is a triplet.

On each cell, the exterior matter register is the 32-dimensional five-mode CAR exterior algebra $\Lambda^*(\mathbb{C}^3 \oplus \mathbb{C}^2)$ in the $\bar{5} = (\bar{3}, 1)_{+1/3} \oplus (1, 2)_{-1/2}$ representation of $(SU(3) \times SU(2) \times U(1))/\mathbb{Z}_6$:

- Bits 0, 1, 2: color anti-triplet modes with $Y = +1/3$, $T_3 = 0$, electric charge $Q = T_3 + Y = +1/3$.
- Bit 3: neutral weak-up mode with $Y = -1/2$, $T_3 = +1/2$, electric charge $Q = 0$.
- Bit 4: charged weak-down mode with $Y = -1/2$, $T_3 = -1/2$, electric charge $Q = -1$.

The material load of a basis state $a \in \{0,\dots,31\}$ is its mode count $n(a) \in \{0,\dots,5\}$, and its electric charge in thirds is $q(a) \in \mathbb{Z}$. The seven-stock low-load primary register
$$H_7 = \Lambda^0 \oplus \Lambda^1(\mathbb{C}^5) \oplus \Lambda^2(\mathbb{C}^2_{\text{weak}})$$
(masks `0, 1, 2, 4, 8, 16, 24`, multiplicities `1, 5, 1`) sits isometrically inside $\Lambda^*(\mathbb{C}^5)$ and is closed under every local seam write.

All three exterior gateways of every cell participate in settling, event logging, and coherent evolution.

## Gauge-forcing premises

The Phase Ledger carrier and complete three-contact sphere satisfy every premise of the OPH gauge-forcing theorem (`paper/deriving_standard_model_gauge_structure_from_observer_overlap_consistency.tex`, `Lean/Screen/A5Commutant.lean`, `Lean/Screen/Z6Descent.lean`):

1. **Faithful, reversible, closed 12-port answers (`FT-CURRENT`):** Across all 24 traceless analyzers and all 157 booked port pulse programs, signed port clicks have exact rank 12/12, Lie-bracket rank 11, strictly positive trace form ($\lambda_{\min} = 0.400$), and zero cross-block (`triplet <-> doublet`) leakage (against an off-block perturbation control that leaks immediately).
2. **Complete-sphere $A_5$ and $2I$ holonomy:** On complete three-contact spheres (Levels 1-4, 100% of homes reached), closed routes from observer 0 generate all 60 proper icosahedral rotations ($A_5$), all 120 elements of the binary icosahedral double cover ($2I$), and unturned doublet sign flips on every level.
3. **Exact $SU(3) \times SU(2) \times U(1)$ seam covariance:** The coherent 3-Kraus seam channel on $H_7 \otimes H_7$ (`coherent_h7_seam_kraus`) is covariant to machine precision under all 12 booked generators of $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$.
4. **$\mathbb{Z}_6$ global gauge descent:** All six central elements of $\mathbb{Z}_6 \subset SU(3) \times SU(2) \times U(1)$ act as $+I_{32}$ across all 32 states of $\Lambda^*(\mathbb{C}^3 \oplus \mathbb{C}^2)$, and all 8 color-singlet states carry whole electric charge $[-1, -1, 0, 0, 0, 0, +1, +1]$ (against a mis-calibrated hypercharge control yielding fractional singlet charges).

## Seam write and coherent ties

Every exterior seam $s = (u, v)$ carries an oriented integer electric flux $E_s \in \mathbb{Z}$ (in thirds of the elementary charge unit). One canonical round traverses the three disjoint Tait perfect matchings $M_0, M_1, M_2$ (`tait_three_matchings`) across all three cyclic symmetric orderings
$$(M_0, M_1, M_2, M_2, M_1, M_0) \;\to\; (M_1, M_2, M_0, M_0, M_2, M_1) \;\to\; (M_2, M_0, M_1, M_1, M_0, M_2),$$
giving 6 micro-steps per seam per round at angle $\theta_{\text{sub}} = \pi / 24$ and step fraction $\Delta t_{\text{sub}} = 1/6$:

1. **Strict unevenness ($|n(a) - n(b)| \ge 2$):** Dissipative one-mode CAR load-evening transfer strictly lowering $\mu = \sum_x n_x^2$ by $2(|n(a) - n(b)| - 1) \ge 2$, conserving load and electric charge, updating
   $$E_s' = E_s + q(a') - q(a),$$
   mapping $|2, 0\rangle / |0, 2\rangle$ in $H_7 \otimes H_7$ to the $SU(2)$ singlet $(|\uparrow, \downarrow\rangle - |\downarrow, \uparrow\rangle)/\sqrt{2}$, and writing a shared strict-repair record.
2. **Coherent fair exchange ($|n(a) - n(b)| = 1$ or unlike-charge single pair):** Unmonitored coherent micro-step
   $$u_s = e^{-i \frac{\Delta t_{\text{sub}}}{2} \frac{E_s^2}{108}}\, e^{-i \theta_{\text{sub}} (I - S_s)}\, e^{-i \frac{\Delta t_{\text{sub}}}{2} \frac{E_s^2}{108}},$$
   where $S_s$ exchanges the two cell stocks whole and shifts $E_s \mapsto E_s + q(b) - q(a)$.
   - On an isolated neutral tie ($E_s = 0$): 6 micro-steps execute $U_s(\pi/4) = e^{-i \frac{\pi}{4}(I - S_s)}$, giving exact 50/50 stay and swap probabilities when measured while preserving relative phase when unmonitored.
   - On an isolated pair of unlike charges ($q \in \{1, 3, 4\}$ thirds): 6 micro-steps natively realize $e^{-i [(\pi/4)(I - S_s) + E_s^2 / 108]}$ (`unlike_pair_round_unitary`), directly discharging Theorems `thm:pair` ($|p - b| > 0.34$ across any two successive visits) and `thm:date` (every visit rate distinct, acting as a local partner clock) of `paper/deriving_the_particle_zoo_from_observer_consistency.tex`.
   - On equal identical states: exact identity.

Tracing out outgoing link flux yields complete CPTP Kraus families on all 1,024 two-cell exterior pairs (`exterior_seam_kraus_cptp_err`), on $H_7 \otimes H_7$ across all 300 directed native seam checks (`seam_kraus`), on the minimal 3-Kraus gauge-covariant $H_7 \otimes H_7$ channel (`coherent_h7_seam_kraus`), and on the 16-dimensional 2-mode weak-load sector (`unified_weak_sector_kraus`).

## Dual-corner circulation step

Because $E_s' = E_s + q(a') - q(a)$ alone changes $E_s$ only where charges cross, every dual corner $f \in \{0,\dots,F-1\}$ (a 5-cell pentagon or 6-cell hexagon ring of combinatorial area $A_f = \text{ring}_f / 6$) carries a magnetic circulation variable $b_f$. Let $D$ be the cell-seam incidence matrix and $C$ the oriented seam-corner curl matrix ($D C = 0$ identically).

- **Reversible dual-corner step (`corner_face_step`, $h = 1/3 < 2/3$):**
  $$b_f' = b_f - \frac{h}{A_f} (C^T E)_f, \qquad E_s' = E_s + h (C b')_s.$$
  Including this local step natively inside the law on complete three-contact spheres discharges the exact hypotheses of `paper/screen_microphysics_and_observer_synchronization.tex` and `Lean/Screen/AreaWeightedFaceStep.lean`:
  - `thm:step`: exact cell Gauss balance $(DE)_u - q_u = \text{const}$ survives any interleaving with seam repairs, positive conserved energy $Q(E, b) = E^T E + b^T A b - h\, b^T C^T E$, and strict finite speed (`Lean/Screen/FaceStepCone.lean`).
  - `thm:bracket`: unique local canonical commutator $[E_s, A_f b_f] = i\kappa C_{sf}$ (Kogut-Susskind).
  - `thm:refinement` and `cor:regular-gaussian`: rigorous $L^2(\Sigma)$ convergence on complete spheres to the 2+1D continuum wave equation $\partial_\tau^2 b = c^2 \Delta_\Sigma b$ on the icosahedron $\Sigma$, and in the quiet ground state of $Q$ (selected by OPH Premise A3) to the 2+1D free massless Gaussian QFT.
  - Twelve copies of this step on the carry rules of $\mathfrak{su}(3) \oplus \mathfrak{su}(2) \oplus \mathfrak{u}(1)$ supply the 2+1D continuum free gauge field (`thm:continuum` of the gauge paper), and its two composite surface channels $(\alpha, \beta)$ feed directly into `thm:normal-translation` and `prop:seam-diamond` of the spacetime paper to reconstruct the 3+1D free massless bulk field inside every observer's causal diamond $D_R$.
- **Compact quantum $U(1)$ dual plaquette (`build_coupled_pentagon_qca`):** On finite interacting rings, the same seam electric cost and dual-corner circulation enter at unified coupling $g_0 = 1$ ($e = \sqrt{3/8}\, g_0$) with raw unweighted hopping and exact Gauss law $E_s = m_{\text{loop}} + q_{\text{tree}}(s)$.

## Multi-round settling and schedule confluence

Strict repairs drop $\mu = \sum_x n_x^2 \in \mathbb{N}$ by at least 2 while ties conserve $\mu$ (`Lean/Geometry/RepairEventJournal.lean`: `strictStep_conserves_load`, `strictStep_drops_mu`, `strict_settling_normalizes`). Multi-round DAG settling terminates with zero remaining strict pairs under both frozen post-round ties (exact 6-schedule confluence, `MultiRoundDAG.one_outcome`) and redrawn classical ties (reaching global $\mu_{\min}$). Under the unified coherent CPTP seam channel (`unified_weak_sector_kraus`), separated strict pairs settle dissipatively into the $\mu_{\min}$ manifold and transition automatically to unitary evolution with constant purity.

## Versioned repair-event and detector journals

In each round $r \ge 0$, every cell records its strict repairs and active detector outcomes into its version-$r$ journal $J_i(r)$ and merges all unseen `(origin, round)` entries from its three neighbours (`run_event_journals`). Unmeasured coherent ties write no classical coin bit, matching `paper/reality_as_consensus_protocol.tex` (`prop:records`, `prop:relative`) and `Lean/EventAlgebra/OperationalBornBridge.lean`: writing a record is a shared commuting projection (Lüders update), whereas non-commuting coherent seam writes keep the law inside the full complex matrix effect algebra where `FiniteBuschGleason.lean` forces the Born trace rule $\mathrm{Tr}(\rho E)$.

Machine-checked theorems in `Lean/Geometry/RepairEventJournal.lean` establish exact causal-cone membership (`eventEntry_iff_causal_cone`: $(o, r, v) \in J_i(R) \iff \text{Reachable}(i, o) \land r + d(i, o) \le R \land v = \text{ev}(o, r)$), overlap agreement (`eventJournal_overlap_agree`), asynchronous publishing confluence (`AsyncEventJournal.async_eventJournal_confluence`), and law sensitivity (`eventJournal_law_sensitive`). Feeding finite-shot Born-rule detector clicks from coherent evolution directly into `run_event_journals` allows observer 0 to reconstruct the 2+1D ballistic wave front and antipodal refocusing strictly from $J_0(H)$, whereas continuously monitored classical-tie journals collapse into diffusion.

## 2+1D quantum fields and 3+1D holographic bulk decoding

On the settled manifold, the cyclic coherent fair-tie seam writes generate the exact one-particle QCA unitary $U_{\text{round}}$ (`build_seam_qca_unitary`, `n_cycles = 1`, zero Phase-2 Hamiltonian):

- **Exact continuum fullerene Dirac multiplet convergence:** Cycling all three seam matchings symmetrically eliminates $O(\theta^2)$ Tait-ordering anisotropy (`G4` multiplet spread drops to ~1.3% on L2 and ~3.6% on L3, tightening $4\times$ to < 0.9% at `n_cycles = 2`), converging cleanly to the icosahedral fullerene 2+1D massless Dirac QFT ($N/2 - 3$ closed-shell Dirac sea from the 6 pentagon monopole zero modes).
- **Exact multi-particle linear response:** On any random settled configuration $n$, flipping observer 0's occupancy yields $\Delta \langle n_j(t) \rangle = (1 - 2 n_0) |U_{\text{round}}^t(j, 0)|^2$ (ballistic propagation $\text{RMS} \propto t^{\sim 1}$, growing antipodal refocusing vs. diffusive classical-tie control $\text{RMS} \propto t^{\sim 0.5}$, $0.0\times$ focus).
- **A3 quiet state, horizon area law, and 3+1D bulk photon:** Under OPH Premise A3 (quiet Dirac sea `C_vac`), pure graph balls obey the horizon perimeter area law and modular first law ($\delta S / \delta \langle K \rangle \to 1$), expanding $J_0 = :\psi^\dagger \psi:$ in pure combinatorial graph-Laplacian harmonics yields exact $\ell = 0$ Ward conservation and a 3+1D Coulomb $1/r$ propagator, and coordinate-free dual-corner monopoles $Q_m = 1, 2$ give $g = 2$.

## Intrinsic operational rulers and clocks

Observers reconstruct three spatial axes, metric distances, curvature, and local clocks directly from Phase Ledger histories without supplied coordinates or calibrations:

- **Three spatial axes (`W-BALL`):** Trivalent observer neighborhoods span rank 3 with exact unit neighbour frame shifts across complete spheres Levels 1-3.
- **12-pentagon radar network, antipodal echo clock, and two-ruler cross-check (`G1`):** Pairwise two-way QCA radar arrival times track the pure graph spectral sphere, fit $S^2$ and $S^3$ equally well, and cross-check the same-circuit vacuum correlation ruler $|C_{0j}|^{-1/2}$ (against $0.0$ for a classical settled Fock state), and yield the mean of the two directed `C-B` timing estimates. The spatial fits do not distinguish the two dimensions or establish de Sitter spacetime.
- **Unread-pair local clock (`thm:date`):** Isolated unlike-charge pairs carry pairwise-distinct swap probabilities across visits, dating signal elapsed rounds directly from local charge records.

## Open links and scope boundaries

1. **Quiet-state selection from hot random starts (Premise A3):** Strict settling eliminates double occupancies ($\mu \to \mu_{\min}$), leaving a hot state on the settled manifold; selecting the quiet ground state (`cor:regular-gaussian` and Dirac sea `C_vac`) uses OPH Premise A3 rather than emerging dynamically from $T = \infty$ bitstrings (dynamical impulse response, radar geometry, and pair clocks hold without A3).
2. **Full-sphere interacting non-Abelian dynamics:** Coupled matter and compact $U(1)$ dual plaquettes are verified exactly on the 1,260-dim Level 2 pentagon; full-sphere multi-plaquette $SU(3) \times SU(2) \times U(1)$ simulation (dynamical global group selection `FT-GLOBAL`, hadron/lepton mass spectrum, CKM/PMNS angles) is open.
3. **Dynamical gravitational backreaction and cosmology:** Regional stress conservation (`G3`), dynamical fixed-volume proper-area backreaction across ten moving observer frames (`G4-G6`), and unfitted cosmic acceleration (`OW-28`) are open.
