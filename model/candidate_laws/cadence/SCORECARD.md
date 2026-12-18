# Scorecard of the Cadence Law

[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · [Receipt](receipt.json)

Each row grades the Cadence Law strictly on its own receipts, blind air-gap journal decodings, full-sphere finite-Hilbert-space runs, tests and Lean proofs across the five parts of OPH and the 31 published OpenWave criteria. No result transfers from reciprocal seam v5, v6 or phase_ledger by ancestry.

## The cell and the seam rule

These checks run on every evaluation.

| What is checked | Why OPH needs it | Result |
| --- | --- | --- |
| The cell has 12 ports and 30 seams with the incidence of the icosahedron | Twelve ports carry the twelve gauge currents. | Pass. Each holder has twelve ports, thirty internal seams and three exterior gateways. [Evidence](SPEC.md#cell-and-finite-memory-carrier) |
| Every seam write is a complete quantum operation | The probabilities of every repair add to one. | Pass. All 300 directed primary seam checks form complete Kraus families restricting the 1,024-dim coherent-tie exterior write to H_7 x H_7. [Evidence](SPEC.md#two-move-local-law-and-cooling-seam-gate) |
| The port generator of the cell is Hermitian | Quantum evolution needs real energies and conserved probability. | Pass. The booked one-stock cell generator is Hermitian; coherent ties and dual-corner beats act unitarily. [Evidence](SPEC.md#two-move-local-law-and-cooling-seam-gate) |
| Every coupling joins two ports that share a seam | A cell acts on its neighbours only. | Pass. The booked cell generator couples adjacent ports; sphere writes act strictly across incident seams and dual corners. [Evidence](SPEC.md#two-move-local-law-and-cooling-seam-gate) |
| All 60 rotations of the cell preserve the generator | The gauge theorem uses every turn of the cell. | Pass. All sixty proper rotations preserve the booked cell hand. [Evidence](SPEC.md#cell-and-finite-memory-carrier) |
| The first level above the ground level is a triplet | The turns of the cell sort its port patterns into pieces of sizes 1, 3, 3 and 5. | Pass. The booked generator has a triplet at the first gap above the lowest level. [Evidence](SPEC.md#cell-and-finite-memory-carrier) |
| One local write per gateway covers complete spheres of 20, 80 and 320 cells | The screen is a sphere of many cells. | Pass. One local write per gateway covers all 30, 120 and 480 gateways of the three spheres. [Evidence](../../evaluation/evaluate.py) |
| Every input is declared, and none is a mass, gauge group or space dimension | These come out of the law and are never put in. | Pass. All declared settings carry provenance and frozen values, with no rest scale, symmetry group or background geometry. [Evidence](candidate.py) |

## 1 · A patch is a history

On complete settled spheres, confluent versioned observer journals carry every repair event and discrete seam click across a strict air gap to the blind 2+1D continuum field decoder, starting from an uncorrelated local thermal product state.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| H-BALL | A journal is a ball of contacts | An observer's history is what reached it, one contact per round. | **Demonstrated.** Proved in Lean for repair-event journals on every finite graph and verified on Levels 1-2 with 0 causal-cone errors, exact asynchronous schedule confluence, blind topology recovery (120/480 seams, 42/162 dual corners), exact Gauss balance across all rounds (1e-10), and 79 / 343 law-sensitive event diffs against 0 for r=0 initial-only journals. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| H-SURFACE | Journals are recovered from the surface | A patch of the surface holds the whole history of its observer. | **Partial.** Causal-cone membership, overlap agreement, and blind contact-graph plus dual-corner reconstruction hold across all audited observers on Levels 1-2. Missing comparison: multi-observer boundary cut recovery of full repair-event journals. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| H-FIELD | A patch reads as a quantum field in 2+1 dimensions | The fields of physics are how observers read their histories. | **Partial.** Blindly decoded across an air gap with zero hand-injected vacuum on one unified law (h=1/3, gamma=1/3, eta=1/2, kappa=1/6): Move 1 settling radiation rings at 2+1D icosahedral drum modes (l=1..3 within 0.13%-0.53% on L2 vs 0.0 for frozen h=0 control); on an interleaved Move 1 + Move 2 L2 trajectory from an uncorrelated thermal start (n_bar = 1), independent 480-seam 4-bit clicks show 7.6x active-settling shift (0.8212 vs 0.1087 drift) and held-out conditioning yields low-l slope -0.980, Vq/Vq_vac = 0.9756, Vp/Vp_vac = 1.0601, Heisenberg 0.5088, 2+1D 1/chord r = 0.99966, and causal two-time C = 1.0011 - 0.3273i; literal 1-bit binary 480-seam clicks replayed from disk independently yield slope -1.116 and 1/chord r = 0.99973; full 12-corner Level 0 finite-Hilbert-space spheres resolve signed kicks at d=2 (4,096 dim) and d=3 (531,441 dim) with zero overflow flags and a certified 5-6 qubit/corner transfer bound on L2. Missing comparison: full-sphere interacting non-Abelian continuum limit. [Evidence](receipt.json) |

## 2 · The patches hold a shared world

Strictly from observer journals, the blind decoder recovers a three-dimensional interior, discrete journal-ball dS_3 causal order, two holographic bulk channels, operational return-strength de Sitter echoes, and raw empirical modular lapse.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| W-BALL | Each observer reconstructs a ball around itself | Space is how observers read their records. | **Partial.** Blindly decoded from arrival versions in observer journals on Levels 1-3: exact rank-3 spatial axes, exact unit neighbour frame shifts, and actual discrete journal-ball inclusion matching dS_3 cap hyperboloid causal order at 99.21% (L1), 99.05% (L2), and 100.00% (1,260/1,260, 84/84 true inclusions at L3). Missing comparison: explicit seven-observer inside-out four-coordinate inversion on repair-event journals. [Evidence](receipt.json) |
| W-FIELD | Surface channels decode into a 3+1D field | Observers see three dimensions of space while their records lie on a two-dimensional sphere. | **Partial.** Strictly from 8,000 unseen held-out residuals of 480-seam click journals on settled L2 (uncorrelated thermal start, zero hand-injected vacuum), the blind decoder forms alpha = sqrt(2) :r^2: and beta = (4pi/sqrt(3)) :r^4:, recovering equal-time 3+1D 1/chord^2 (r = 0.92537), 1/chord^4 (r = 0.97411), Lemma ratio 0.9655 (target 1.0), and orthogonality 0.0403, plus unequal-time ordered <aa> = [3.779, -2.621] +/- 0.258 vs 4 C^2 = [3.580, -2.621] and <bb>, <ab> consistent with 128 pi^2 C^4 and 0 within 0.7 sigma; literal 1-bit binary 480-seam clicks replayed from disk independently yield alpha 0.93534 and beta 0.99316. Missing comparison: interacting massive composite bulk channels on a full sphere. [Evidence](receipt.json) |
| W-ORDER | Who read whose record is one causal order | Observers agree on which event came before which. | **Demonstrated.** Proved in Lean for repair-event journals and source-net layered orders, and verified with exact asynchronous schedule confluence, 0 overlap disagreements, exact 4,096-dim Level 0 quantum DAG confluence (4.96e-12), and 100% discrete journal-ball dS_3 causal order match at Level 3. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| G1 | Common proper geometry and observer frames | Einstein's equation compares regions of one shared geometry. | **Partial.** Blindly decoded on cooled settled L3 (<n> = 0.0534, ||E_mat|| = 15.10) noisy 4-copy triggered relays across baselines d = 2, 3, 4 (64/64 triggers, 0/128 passive false alarms each, archived and replayed from disk): return tail scales as m^(-0.976) and the operational return-strength clock matches de Sitter log ratios within 0.93%-8.05% (d=4: 0.5811 +/- 0.0038 vs 0.5866; d=3: 0.5967 +/- 0.0038 vs 0.5757), rejecting the flat constant-rate count clock (1.0) at >90 sigma, with 12-hemisphere empirical L2 lapse median r = 0.8382 (RMS 0.2638). Missing comparison: independent physical clock at nonzero bulk depth z > 0 and relativistic frame shifts across moving observers. [Evidence](receipt.json) |
| G2 | Regional entropy measures the matter stress | Gravity follows from entropy when entropy measures matter. | **Partial.** Raw empirical held-out residual covariances on settled L2 show positive hemisphere modular lapse correlation across all 12 symmetric pentagon hemispheres (median r = 0.8382, range [0.612, 0.963], zero-fit abs RMS = 0.2638) without hand-injecting a vacuum or substituting analytic mode variances. Missing comparison: independent regional stress-flux calibration on interacting states. [Evidence](receipt.json) |
| G3 | Independent conservation of the regional matter stress | Energy and momentum are conserved in our world. | **Open.** Not yet measured directly on Cadence Law interacting trajectories. [Evidence](SPEC.md#open-links-and-scope-boundaries) |
| G4 | Stationary generalized entropy at fixed proper volume | Stationary entropy at fixed volume gives Einstein's equation. | **Open.** Dynamical fixed-volume proper-area backreaction has not yet been measured on the Cadence Law. [Evidence](SPEC.md#open-links-and-scope-boundaries) |
| G5 | Ten timelike observers and shrinking-ball error control | Ten frames fix all ten components of Einstein's equation. | **Open.** Finite Einstein tower is proved in Lean; ten moving observer frames have not yet been simulated on Cadence Law records. [Evidence](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) |
| G6 | Universal coupling and one positive Newton constant | One Newton constant holds for all matter. | **Open.** Universal equivalence-principle coupling and independent G_N calibration have not yet been measured on Cadence Law dynamics. [Evidence](SPEC.md#open-links-and-scope-boundaries) |

## 3 · Layer 1 computes the laws

Each echosahedral cell (5 qubits) and dual corner (finite d-level canonical register) executes Move 1 fair settling and Move 2 dual-corner beats with sharp 1-qubit cooling seam flags.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| FT-SEAM | One fair repair rule | Every settled record and coherent tie comes from this single local rule. | **Demonstrated.** Exact CPTP completeness holds on 1,024 exterior pairs (2.22e-16), 49-dim H_7 (2.22e-16), minimal 3-Kraus H_7 (2.22e-16), and the unified 1-qubit cooling seam gate (gamma=1/3, eta=1/2) across d=2..16 (2.22e-16 to 2.66e-15) with exact 50/50 cyclic fair tie; complete settling leaves 0 strict pairs on Levels 0-3, and eta = 1/2 cools unconditional L2 occupation from 1.0 to 0.0364 forever (vs 28.11 heating runaway at eta = 0). [Evidence](receipt.json) |
| FT-CONFLUENCE | Every order of service gives one history | Shared facts cannot depend on who repairs first. | **Demonstrated.** Proved in Lean for multi-round DAG settling and asynchronous repair-event journals; verified with 0 mismatches across 6 topological settling schedules on Levels 0-2, exact 4,096-dim Level 0 quantum DAG confluence (4.96e-12), and exact asynchronous journal SHA-256 confluence on Levels 1-2. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| FT-LOCAL | No signal without contact | An observer learns of a distant change only through contacts. | **Demonstrated.** Every Move 1 seam write and Move 2 finite-memory cooling seam gate is local and CPTP/unitary with zero overflow flags; strict-settled singlets satisfy exact spacelike no-signalling (0.0) and disjoint cooling seam gates commute identically. [Evidence](receipt.json) |
| FT-BORN | Records obey the quantum rules | Measured frequencies follow the Born rule. | **Demonstrated.** Proved in Lean for every finite quantum system; directly verified on Cadence sharp projective Lueders readouts (repeatability 3.93e-17 on cells and 5.05e-16 on the 1-qubit seam flag), non-commuting finite corner [X_8, P_8] (norm 7.48), exact Tsirelson CHSH = 2.828427 (40,000 shots: 2.8284) on a strict-settled singlet vs 1.4136 classical control, and unique A3 MaxEnt local thermal minimizer at d=16. [Evidence](../../../Lean/EventAlgebra/FiniteBuschGleason.lean) |
| FT-CURRENT | Twelve faithful port answers force su(3) + su(2) + u(1) | The gauge algebra comes out of the twelve-port cell. | **Demonstrated.** Direct Cadence audit confirms faithful 12/12 port click rank (min singular value 0.118207), Lie-bracket rank 11, positive trace form (0.4), 0.0 cross-block leakage across all 157 pulse programs (vs 0.009632 off-block control), full A_5 (60) and 2I (120) closed-loop holonomies on complete spheres Levels 1-4, and exact SU(3) x SU(2) x U(1) covariance of the 3-Kraus seam channel (3.67e-17), discharging Lean/Screen/A5Commutant.lean. [Evidence](../../../Lean/Screen/A5Commutant.lean) |
| FT-GLOBAL | Global gauge group | The global group decides which charges can occur. | **Partial.** Exact Z_6 triviality holds to 3.49e-15 across all 32 states of the 5-qubit carrier Lambda^*(C^3 (+) C^2) with integer electric charge on all 8 color singlets (vs bad-Y control yielding fractional charges and Z_6 err 2.0), matching Lean/Screen/Z6Descent.lean. Missing comparison: dynamical non-Abelian SU(3) multi-plaquette loop selection. [Evidence](../../../Lean/Screen/Z6Descent.lean) |
| FT-PAIRS | Paired unlike charges stay distinguishable | Particles are differences that comparisons keep finding. | **Partial.** Move 1's cyclic 6-substep seam write with E_s^2 / 108 natively discharges Particle Paper thm:pair (min 2-visit unread vs copied gap 0.5000, 0.4191, 0.3460 for q = 1, 3, 4) and thm:date (all 261 visit rates distinct). Missing comparison: long-duration interacting pair survival on an open sphere. [Evidence](receipt.json) |
| FT-MATTER | Which excitation is which particle | Quarks, leptons, gauge bosons and Higgs make up the matter of our world. | **Open.** Move 1 provides the five-mode exterior carrier, strict-settled SU(2) singlet, and unlike-charge pair clock; interacting full-sphere fermion, hadron, weak-boson, and family mass identifications remain open on the Cadence Law. [Evidence](SPEC.md#open-links-and-scope-boundaries) |

## 4 · Layer 2 lives in that world

Composite observers are patches of many cells executing the same interface.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| PATCH-OBSERVER | A patch of observers is an observer | A composite observer has one history, like a cell. | **Demonstrated.** Proved in Lean for every finite contact graph and compatible with repair-event journals. [Evidence](../../../Lean/Geometry/PatchObserver.lean) |

## 5 · The loop closes

The self-reference hypothesis identifies our universe with the level 202 echosahedral sphere.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| SIZE-202 | The level 202 sphere and the observed vacuum | The size of the sphere sets the cosmological constant that observers measure. | **Partial.** Shared screen-size calculation gives Lambda = 1.0708e-52 m^-2 with supplied cell area and horizon reading; level 202 is chosen from data and sits 4.3 sigma low against galaxy-distance fits. [Evidence](../../cosmology.py) |

## OpenWave empirical criteria

The 31 published OpenWave criteria read strictly on the Cadence Law. No result transfers from v5, v6 or phase_ledger by ancestry. All expected upstream marks stay at 🚧.

0 demonstrated, 7 partial and 24 open of 31. Forecast: 31 without credit (🚧). Only the OpenWave maintainers award marks.

| Row | Criterion | Assessment | Expected |
| --- | --- | --- | --- |
| OW-01 | Charge quantization | **Partial.** Exact Z_6 descent (3.49e-15) gives whole charge on all 8 color singlets and exact Gauss balance (1e-10). Exclude separated fractional charges on interacting dynamics. [Evidence](OPENWAVE.md#ow-01-charge-quantization) | 🚧 |
| OW-02 | Electron rest energy (mass) | **Open.** No localized electron rest-energy anchor has been measured on the Cadence Law. Isolate a localized interacting state and test a held-out scale. [Evidence](OPENWAVE.md#ow-02-electron-rest-energy) | 🚧 |
| OW-03 | de Broglie clock (Zitterbewegung) | **Open.** No self-starting internal particle clock has been measured on the Cadence Law. Measure a frequency-rigid internal clock on an interacting bound state. [Evidence](OPENWAVE.md#ow-03-de-broglie-clock) | 🚧 |
| OW-04 | Particle stability (Derrick escape) | **Open.** No localized interacting particle stability run exists on the Cadence Law. Demonstrate persistent localized particle motion on an open sphere. [Evidence](OPENWAVE.md#ow-04-particle-stability) | 🚧 |
| OW-05 | Magnetic moment μ (g ≈ 2, magnetostatics) | **Open.** No localized dipole precession run exists on the Cadence Law. Measure Larmor dipole precession on an interacting bound electron. [Evidence](OPENWAVE.md#ow-05-magnetic-moment) | 🚧 |
| OW-06 | Angular momentum J (spin ℏ/2) | **Open.** Strict settling yields an SU(2) singlet with CHSH = 2*sqrt(2) on the exterior carrier. Measure operational hbar/2 transfer on interacting bound states. [Evidence](OPENWAVE.md#ow-06-angular-momentum) | 🚧 |
| OW-07 | Spin-½ statistics (720° double cover) | **Open.** Exterior matter register obeys CAR anticommutation. Measure 360/720-degree interference directly on two interacting bound cores. [Evidence](OPENWAVE.md#ow-07-spin-half-statistics) | 🚧 |
| OW-08 | Antimatter + annihilation | **Open.** No pair annihilation run exists on the Cadence Law. Simulate pair annihilation into dual-corner radiation. [Evidence](OPENWAVE.md#ow-08-antimatter-and-annihilation) | 🚧 |
| OW-09 | Neutrinos (neutral states) | **Open.** Neutral Q=0 weak-up mode sits in the exterior carrier. Identify neutral decay products in real-time weak decay. [Evidence](OPENWAVE.md#ow-09-neutrinos) | 🚧 |
| OW-10 | Neutrino oscillations (PMNS) | **Open.** No neutrino mixing calculation exists on the Cadence Law. Derive three-flavour oscillations and PMNS angles. [Evidence](OPENWAVE.md#ow-10-neutrino-oscillations) | 🚧 |
| OW-11 | Lepton mass spectrum (μ, τ) | **Open.** No charged-lepton spectrum exists on the Cadence Law. Resolve three charged-lepton masses. [Evidence](OPENWAVE.md#ow-11-lepton-mass-spectrum) | 🚧 |
| OW-12 | Quarks | **Open.** Carrier C^3 anti-triplet carries fractional charge +1/3. Derive quark confinement and scattering on interacting SU(3) dynamics. [Evidence](OPENWAVE.md#ow-12-quarks) | 🚧 |
| OW-13 | Baryons: bound state (p, n) | **Open.** No baryon bound-state run exists on the Cadence Law. Recover a bound three-quark baryon. [Evidence](OPENWAVE.md#ow-13-baryons-bound-state) | 🚧 |
| OW-14 | Baryons: mass ordering + charge profile | **Open.** No nucleon mass-splitting or charge-profile calculation exists on the Cadence Law. Compute neutron-proton mass splitting and charge profiles. [Evidence](OPENWAVE.md#ow-14-baryons-mass-ordering-and-charge-profile) | 🚧 |
| OW-15 | Baryons: exact masses | **Open.** No nucleon rest-energy calculation exists on the Cadence Law. Predict nucleon rest energies in MeV. [Evidence](OPENWAVE.md#ow-15-baryons-exact-masses) | 🚧 |
| OW-16 | Deuteron (binding + quadrupole) | **Open.** No deuteron calculation exists on the Cadence Law. Demonstrate deuteron binding and quadrupole. [Evidence](OPENWAVE.md#ow-16-deuteron) | 🚧 |
| OW-17 | Nuclear structure (levels, halos) | **Open.** No nuclear spectrum exists on the Cadence Law. Recover nuclear spectra and halo lifetimes. [Evidence](OPENWAVE.md#ow-17-nuclear-structure) | 🚧 |
| OW-18 | Mesons (π, K) | **Open.** No meson calculation exists on the Cadence Law. Identify mesons and simulate strange decay. [Evidence](OPENWAVE.md#ow-18-mesons) | 🚧 |
| OW-19 | Dark matter candidate | **Open.** No dark-matter state or galactic profile exists on the Cadence Law. Derive a dark-matter candidate or unfitted galactic profile. [Evidence](OPENWAVE.md#ow-19-dark-matter-candidate) | 🚧 |
| OW-20 | Electric force (Coulomb 1/r, electrostatics) | **Partial.** Exact Gauss balance (1e-10) in J_0 and dynamically conditioned 1/chord (0.99966 4-bit, 0.99973 1-bit) plus 3+1D (alpha, beta) channels. Measure static work between separated charges with unfitted alpha. [Evidence](OPENWAVE.md#ow-20-electric-force) | 🚧 |
| OW-21 | Lorentz covariance (+ Coulomb = EM) | **Partial.** Discrete journal-ball inclusion matches dS_3 causal order (100% at L3) and two-time correlations recover causal Re/Im response. Measure boost contraction and clock dilation on moving observer patches. [Evidence](OPENWAVE.md#ow-21-lorentz-covariance) | 🚧 |
| OW-22 | Strong force: confinement | **Open.** Exact SU(3) covariance holds on Move 1's seam channel (1.94e-17). Simulate multi-plaquette non-Abelian SU(3) string tension. [Evidence](OPENWAVE.md#ow-22-strong-force-confinement) | 🚧 |
| OW-23 | Running coupling | **Open.** No running-coupling extraction exists on the Cadence Law. Measure Uehling running and asymptotic freedom across scales. [Evidence](OPENWAVE.md#ow-23-running-coupling) | 🚧 |
| OW-24 | Weak force: muon decay | **Open.** No muon decay simulation exists on the Cadence Law. Simulate real-time muon decay. [Evidence](OPENWAVE.md#ow-24-weak-force-muon-decay) | 🚧 |
| OW-25 | Weak force: beta decay (n → p) | **Open.** No beta decay simulation exists on the Cadence Law. Simulate beta decay and parity violation. [Evidence](OPENWAVE.md#ow-25-weak-force-beta-decay) | 🚧 |
| OW-26 | Gravity: Newton limit (GEM) | **Partial.** Raw empirical held-out residual covariances on settled L2 correlate with hemisphere modular lapse across all 12 pentagon hemispheres (median r = 0.8382). Establish dynamical area contraction, ten-frame Einstein recovery, probe attraction and unfitted G_N. [Evidence](OPENWAVE.md#ow-26-gravity-newton-limit) | 🚧 |
| OW-27 | Gravity: local metric phenomena | **Partial.** Cooled settled L3 triggered relays across d=2,3,4 (0/128 false alarms) match de Sitter log ratios within 0.93%-8.05%. Measure optical light bending and clock delay around a localized mass, plus an independent clock at z > 0. [Evidence](OPENWAVE.md#ow-27-gravity-local-metric-phenomena) | 🚧 |
| OW-28 | Cosmology: Λ / cosmic acceleration | **Open.** Uses shared Level 202 calculation without Cadence dynamics. Derive horizon scale and cosmic acceleration without a fitted constant. [Evidence](OPENWAVE.md#ow-28-cosmology) | 🚧 |
| OW-29 | EM waves (Maxwell) | **Partial.** Blindly decoded settling radiation rings at 2+1D continuum drum modes (0.13%-0.53% err, Gauss 1e-10) and Level 0 d=2,3 quantum spheres resolve signed kicks. Time transverse EM exchange between separated matter receivers on an interacting sphere. [Evidence](OPENWAVE.md#ow-29-em-waves) | 🚧 |
| OW-30 | Quantum wave equation (Klein-Gordon) | **Partial.** Held-out conditional residuals on settled L2 recover 2+1D massless scalar scaling (slope -0.980, Heisenberg 0.5088) and two-time causal response. Measure massive Klein-Gordon dispersion on interacting composite wavepackets. [Evidence](OPENWAVE.md#ow-30-quantum-wave-equation) | 🚧 |
| OW-31 | Orbital quantization (atomic structure) | **Open.** No atomic orbital spectrum exists on the Cadence Law. Resolve bound atomic orbitals on interacting dynamics. [Evidence](OPENWAVE.md#ow-31-orbital-quantization) | 🚧 |

`python -m model.candidate_laws.cadence.evaluate_law --criterion ID` prints the requirement and the evidence of one row.
