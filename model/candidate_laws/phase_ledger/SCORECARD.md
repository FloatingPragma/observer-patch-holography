# Scorecard of the Phase Ledger Law

[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · [Receipt](receipt.json)

⚠️ [Record audit, 18 December](../audit_20261218/CADENCE_PHASE.md). The propagation test uses a separate preparation with independent detector ensembles. It cannot establish a field fit to the settling journal. The six-step product and the single exponential differ for unlike charges. These are the candidate authors’ grades. The [seven-law table](../README.md) gives the independent assessment.

## The cell and the seam rule

These checks run on every evaluation.

| What is checked | Why OPH needs it | Result |
| --- | --- | --- |
| The cell has 12 ports and 30 seams with the incidence of the icosahedron | Twelve ports carry the twelve gauge currents. | Pass. Each holder has twelve ports, thirty internal seams and three exterior gateways. [Evidence](SPEC.md#cell-and-exterior-carrier) |
| Every seam write is a complete quantum operation | The probabilities of every repair add to one. | Pass. All 300 directed primary seam checks form complete Kraus families restricting the 1,024-dim coherent-tie exterior write to H_7 x H_7. [Evidence](SPEC.md#seam-write-and-coherent-ties) |
| The port generator of the cell is Hermitian | Quantum evolution needs real energies and conserved probability. | Pass. The booked one-stock cell generator is Hermitian; coherent ties and dual-corner circulation act unitarily on settled states. [Evidence](SPEC.md#seam-write-and-coherent-ties) |
| Every coupling joins two ports that share a seam | A cell acts on its neighbours only. | Pass. The booked cell generator couples adjacent ports; sphere writes act strictly across incident seams and 5- or 6-cell dual corners. [Evidence](SPEC.md#dual-corner-circulation-step) |
| All 60 rotations of the cell preserve the generator | The gauge theorem uses every turn of the cell. | Pass. All sixty proper rotations preserve the booked cell hand. [Evidence](SPEC.md#cell-and-exterior-carrier) |
| The first level above the ground level is a triplet | The turns of the cell sort its port patterns into pieces of sizes 1, 3, 3 and 5. | Pass. The booked generator has a triplet at the first gap above the lowest level. [Evidence](SPEC.md#cell-and-exterior-carrier) |
| One local write per gateway covers complete spheres of 20, 80 and 320 cells | The screen is a sphere of many cells. | Pass. One local write per gateway covers all 30, 120 and 480 gateways of the three spheres. [Evidence](../../evaluation/evaluate.py) |
| Every input is declared, and none is a mass, gauge group or space dimension | These come out of the law and are never put in. | Pass. All declared settings carry provenance and frozen values, with no rest scale, symmetry group or background geometry. [Evidence](candidate.py) |

## 1 · A patch is a history

On the settled sphere each observer's repair-event journal holds its causal cone, and coherent seam ties plus dual-corner circulation read as 2+1D quantum fields.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| H-BALL | A journal is a ball of contacts | An observer's history is what reached it, one contact per round. | **Demonstrated.** Proved in Lean for repair-event journals on every finite graph and verified on Levels 1-2 with 0 causal-cone errors, 0 event-value errors, 6-schedule confluence, exact observer-0 strict-repair recovery (4/4, 14/14) and 147 / 1,388 law-sensitive event diffs against 0 for r=0 initial-only journals. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| H-SURFACE | Journals are recovered from the surface | A patch of the surface holds the whole history of its observer. | **Partial.** Causal-cone membership and overlap agreement hold across all audited observers on Levels 1-2. Missing comparison: multi-observer boundary cut recovery of full repair-event journals. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| H-FIELD | A patch reads as a quantum field in 2+1 dimensions | The fields of physics are how observers read their histories. | **Partial.** Pure coherent seam ties (theta_sub = pi/24) produce ballistic 2+1D Dirac QCA propagation (RMS ~ t^0.866-0.941, focus 2.72x->6.61x vs classical diffusive control t^0.55 and 0.0x focus), exact closed-shell Dirac sea (37, 157, 637), and dual-corner circulation unfreezes 2D E_s (Gauss err 1.16e-16, focus 3.52x->7.87x vs 0.0 frozen control). Missing comparison: quiet-state selection (A3) from hot settled bitstrings and full-sphere interacting gauge-matter convergence. [Evidence](receipt.json) |

## 2 · The patches hold a shared world

From surface records observers reconstruct a three-dimensional interior, a shared causal order, intrinsic rulers, and gravity (G1 to G6).

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| W-BALL | Each observer reconstructs a ball around itself | Space is how observers read their records. | **Partial.** Pure graph balls obey the horizon area law (0.978->0.995) and the QCA timing fit favors spheres over the tested flat geometries. S2 and S3 tie. Missing comparison: explicit seven-observer inside-out four-coordinate inversion on repair-event journals. [Evidence](receipt.json) |
| W-FIELD | Surface channels decode into a 3+1D field | Observers see three dimensions of space while their records lie on a two-dimensional sphere. | **Partial.** Expanding the QCA conserved bilinear J_0 in pure combinatorial graph-Laplacian harmonics yields exact l=0 Ward conservation (3.09e-29 at L3) and a correlation with the inverse-wave-number template (0.99924 at L2, 0.99883 at L3) with zero external coordinates. Missing comparison: interacting massive composite bulk channels on a full sphere. [Evidence](receipt.json) |
| W-ORDER | Who read whose record is one causal order | Observers agree on which event came before which. | **Demonstrated.** Proved in Lean for repair-event journals and source-net layered orders, and verified with exact 6-schedule confluence and 0 overlap disagreements across Levels 1-2. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| G1 | Common proper geometry and observer frames | Einstein's equation compares regions of one shared geometry. | **Partial.** Level 2 12-pentagon QCA radar fits S2 and S3 equally well (both 0.11151) ahead of flat 3D (0.23528) and flat 2D (0.34148), cross-checks the same-circuit correlation ruler |C_0j|^(-1/2) at r = 0.97101 (classical Fock control 0.0), and gives C-B 14.283 circuit rounds. Spacetime dimension and de Sitter geometry remain undetermined. Missing comparison: relativistic frame shifts across moving observers. [Evidence](receipt.json) |
| G2 | Regional entropy measures the matter stress | Gravity follows from entropy when entropy measures matter. | **Partial.** Pure graph balls in the Phase Ledger QCA obey the horizon perimeter area law (r = 0.97751 -> 0.99141 -> 0.99475 across L1-L3, volume corr ~ 0) and modular first law (dS/dK = 0.9971 at L1, eps = 1e-4, positive relative entropy). Missing comparison: independent regional stress-flux calibration on interacting states. [Evidence](receipt.json) |
| G3 | Independent conservation of the regional matter stress | Energy and momentum are conserved in our world. | **Open.** Not yet measured directly on Phase Ledger interacting trajectories. [Evidence](SPEC.md#open-links-and-scope-boundaries) |
| G4 | Stationary generalized entropy at fixed proper volume | Stationary entropy at fixed volume gives Einstein's equation. | **Open.** Dynamical fixed-volume proper-area backreaction has not yet been measured on the Phase Ledger Law. [Evidence](SPEC.md#open-links-and-scope-boundaries) |
| G5 | Ten timelike observers and shrinking-ball error control | Ten frames fix all ten components of Einstein's equation. | **Open.** Finite Einstein tower is proved in Lean; ten moving observer frames have not yet been simulated on Phase Ledger records. [Evidence](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) |
| G6 | Universal coupling and one positive Newton constant | One Newton constant holds for all matter. | **Open.** Universal equivalence-principle coupling and independent G_N calibration have not yet been measured on Phase Ledger dynamics. [Evidence](SPEC.md#open-links-and-scope-boundaries) |

## 3 · Layer 1 computes the laws

Each echosahedral cell executes the Phase Ledger Law on its five-mode exterior carrier, oriented seam fluxes, and dual-corner rings.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| FT-SEAM | One fair repair rule | Every settled record and coherent tie comes from this single local rule. | **Demonstrated.** Exact CPTP completeness holds on all 1,024 exterior pairs (2.22e-16), 49-dim H_7 x H_7 across all 300 checks (2.22e-16), and 16-dim weak sector (3.2e-16) with exact 50/50 isolated 1-round fair tie; multi-round settling eliminates all strict pairs on Levels 1-3 and the 256-dim unified CPTP channel settles |2,1,0,0> to mu=3.0 (P_dbl = 1.41e-24) before evolving unitarily. [Evidence](receipt.json) |
| FT-CONFLUENCE | Every order of service gives one history | Shared facts cannot depend on who repairs first. | **Demonstrated.** Proved in Lean for multi-round DAG settling and asynchronous repair-event journals; verified with 0 mismatches across 6 topological schedules on Levels 1-3 (frozen ties), 0 mismatches across 4 schedules to global_mu_min (redrawn ties), exact 6-schedule journal confluence on Levels 1-2, and Tait vs ballot QCA schedule invariance on Level 2. [Evidence](../../../Lean/Geometry/RepairEventJournal.lean) |
| FT-LOCAL | No signal without contact | An observer learns of a distant change only through contacts. | **Demonstrated.** The seam channel is CPTP. Three palindromic sweeps bound support by 15 hops per cyclic round. The pentagon kick leaves the remote occupation unchanged at t=0. Its unpolarized change peaks at magnitude 0.20702 in circuit round 7. The continuous response depends on the supplied polarization. [Evidence](receipt.json) |
| FT-BORN | Records obey the quantum rules | Measured frequencies follow the Born rule. | **Demonstrated.** Proved in Lean for every finite quantum system; the Phase Ledger Law acts strictly by CPTP and unitary maps on finite cell registers. [Evidence](../../../Lean/EventAlgebra/FiniteBuschGleason.lean) |
| FT-CURRENT | Twelve faithful port answers force su(3) + su(2) + u(1) | The gauge algebra comes out of the twelve-port cell. | **Partial.** The carrier satisfies all native cell, Hermitian, locality, rotation and triplet checks and the A_5 commutant theorem is proved in Lean. Missing comparison: direct 12-port contrast rank audit on Phase Ledger QCA trajectories. [Evidence](../../../Lean/Screen/A5Commutant.lean) |
| FT-GLOBAL | Global gauge group | The global group decides which charges can occur. | **Open.** Non-Abelian loop and Z_6 descent audits have not yet been run directly on Phase Ledger dynamics. [Evidence](../../../Lean/Screen/Z6Descent.lean) |
| FT-PAIRS | Paired unlike charges stay distinguishable | Particles are differences that comparisons keep finding. | **Partial.** On the exact 1,260-dim coupled Level 2 pentagon at g_0 = 1, compact U(1) plaquettes sustain deconfined magnetic flux (<cos Phi_em> = 0.77659 vs 0.0 for beta=0) and causal transport. Missing comparison: long-duration pair survival on an open interacting sphere. [Evidence](receipt.json) |
| FT-MATTER | Which excitation is which particle | Quarks, leptons, gauge bosons and Higgs make up the matter of our world. | **Partial.** Phase Ledger establishes the closed-shell spin-1/2 Dirac sea (N/2 - 3), g = 1.99999 under dual-corner monopoles, coordinate-free 3+1D bulk photon J_0, 2D Maxwell waves, and a spin-1/2 Kramers doublet ground state on the coupled pentagon. Missing comparison: interacting full-sphere hadron, weak-boson and family mass spectrum. [Evidence](receipt.json) |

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

The 31 published OpenWave criteria read strictly on the Phase Ledger Law. No result transfers from another law by ancestry. All expected upstream marks stay at 🚧.

0 demonstrated, 8 partial and 23 open of 31. Forecast: 31 without credit (🚧). Only the OpenWave maintainers award marks.

| Row | Criterion | Assessment | Expected |
| --- | --- | --- | --- |
| OW-01 | Charge quantization | **Open.** Declared carrier charges obey exact l=0 Ward conservation (3.09e-29 at L3). Exclude separated fractional charges on interacting dynamics. [Evidence](OPENWAVE.md#ow-01-charge-quantization) | 🚧 |
| OW-02 | Electron rest energy (mass) | **Open.** No localized electron rest-energy anchor has been measured on the Phase Ledger Law. Isolate a localized interacting state and test a held-out scale. [Evidence](OPENWAVE.md#ow-02-electron-rest-energy) | 🚧 |
| OW-03 | de Broglie clock (Zitterbewegung) | **Open.** No self-starting internal clock has been measured on the Phase Ledger Law. Measure a frequency-rigid internal clock on an interacting bound state. [Evidence](OPENWAVE.md#ow-03-de-broglie-clock) | 🚧 |
| OW-04 | Particle stability (Derrick escape) | **Open.** Coupled 1,260-dim pentagon shows causal propagation without tree trapping. Demonstrate persistent localized particle motion on an open sphere. [Evidence](OPENWAVE.md#ow-04-particle-stability) | 🚧 |
| OW-05 | Magnetic moment μ (g ≈ 2, magnetostatics) | **Partial.** Coordinate-free dual-corner monopoles on the Level 2 QCA measure g = 1.99999. Measure Larmor dipole precession on an interacting bound electron. [Evidence](OPENWAVE.md#ow-05-magnetic-moment) | 🚧 |
| OW-06 | Angular momentum J (spin ℏ/2) | **Partial.** Level 1-3 QCA fills the exact spin-1/2 Dirac sea (N/2 - 3) and the coupled pentagon ground state is a Kramers doublet. Measure operational hbar/2 transfer on interacting records. [Evidence](OPENWAVE.md#ow-06-angular-momentum) | 🚧 |
| OW-07 | Spin-½ statistics (720° double cover) | **Open.** Carrier obeys CAR anticommutation and QCA fills spin-1/2 shells. Measure 360/720-degree interference directly on two interacting bound cores. [Evidence](OPENWAVE.md#ow-07-spin-half-statistics) | 🚧 |
| OW-08 | Antimatter + annihilation | **Open.** No pair annihilation run exists on the Phase Ledger Law. Simulate pair annihilation into dual-corner radiation. [Evidence](OPENWAVE.md#ow-08-antimatter-and-annihilation) | 🚧 |
| OW-09 | Neutrinos (neutral states) | **Open.** Neutral Q=0 weak-up mode sits in the exterior carrier. Identify neutral decay products in real-time weak decay. [Evidence](OPENWAVE.md#ow-09-neutrinos) | 🚧 |
| OW-10 | Neutrino oscillations (PMNS) | **Open.** No neutrino mixing calculation exists on the Phase Ledger Law. Derive three-flavour oscillations and PMNS angles. [Evidence](OPENWAVE.md#ow-10-neutrino-oscillations) | 🚧 |
| OW-11 | Lepton mass spectrum (μ, τ) | **Open.** No charged-lepton spectrum exists on the Phase Ledger Law. Resolve three charged-lepton masses. [Evidence](OPENWAVE.md#ow-11-lepton-mass-spectrum) | 🚧 |
| OW-12 | Quarks | **Open.** Carrier C^3 triplet carries fractional charge +1/3. Derive quark confinement and scattering on interacting SU(3) dynamics. [Evidence](OPENWAVE.md#ow-12-quarks) | 🚧 |
| OW-13 | Baryons: bound state (p, n) | **Open.** No baryon bound-state run exists on the Phase Ledger Law. Recover a bound three-quark baryon. [Evidence](OPENWAVE.md#ow-13-baryons-bound-state) | 🚧 |
| OW-14 | Baryons: mass ordering + charge profile | **Open.** No nucleon mass-splitting or charge-profile calculation exists on the Phase Ledger Law. Compute neutron-proton mass splitting and charge profiles. [Evidence](OPENWAVE.md#ow-14-baryons-mass-ordering-and-charge-profile) | 🚧 |
| OW-15 | Baryons: exact masses | **Open.** No nucleon rest-energy calculation exists on the Phase Ledger Law. Predict nucleon rest energies in MeV. [Evidence](OPENWAVE.md#ow-15-baryons-exact-masses) | 🚧 |
| OW-16 | Deuteron (binding + quadrupole) | **Open.** No deuteron calculation exists on the Phase Ledger Law. Demonstrate deuteron binding and quadrupole. [Evidence](OPENWAVE.md#ow-16-deuteron) | 🚧 |
| OW-17 | Nuclear structure (levels, halos) | **Open.** No nuclear spectrum exists on the Phase Ledger Law. Recover nuclear spectra and halo lifetimes. [Evidence](OPENWAVE.md#ow-17-nuclear-structure) | 🚧 |
| OW-18 | Mesons (π, K) | **Open.** No meson calculation exists on the Phase Ledger Law. Identify mesons and simulate strange decay. [Evidence](OPENWAVE.md#ow-18-mesons) | 🚧 |
| OW-19 | Dark matter candidate | **Open.** No dark-matter state or galactic profile exists on the Phase Ledger Law. Derive a dark-matter candidate or unfitted galactic profile. [Evidence](OPENWAVE.md#ow-19-dark-matter-candidate) | 🚧 |
| OW-20 | Electric force (Coulomb 1/r, electrostatics) | **Partial.** Coordinate-free graph-Laplacian J_0 gives Ward leak 3.09e-29 at L3 and 3+1D Coulomb 1/r correlation 0.99924 (L2) and 0.99883 (L3). Measure static work between separated charges with unfitted alpha. [Evidence](OPENWAVE.md#ow-20-electric-force) | 🚧 |
| OW-21 | Lorentz covariance (+ Coulomb = EM) | **Partial.** QCA obeys strict 1-round light cone, ballistic RMS ~ t^0.941 (vs classical t^0.553), 6.61x refocusing, and exact t=0 no-signalling. Measure boost contraction and clock dilation on moving observer patches. [Evidence](OPENWAVE.md#ow-21-lorentz-covariance) | 🚧 |
| OW-22 | Strong force: confinement | **Open.** Unified g_0 = 1 keeps U(1) plaquettes deconfined (<cos Phi_em> = 0.77659 vs 0.0 control). Simulate multi-plaquette non-Abelian SU(3) string tension. [Evidence](OPENWAVE.md#ow-22-strong-force-confinement) | 🚧 |
| OW-23 | Running coupling | **Open.** No running-coupling extraction exists on the Phase Ledger Law. Measure Uehling running and asymptotic freedom across scales. [Evidence](OPENWAVE.md#ow-23-running-coupling) | 🚧 |
| OW-24 | Weak force: muon decay | **Open.** No muon decay simulation exists on the Phase Ledger Law. Simulate real-time muon decay. [Evidence](OPENWAVE.md#ow-24-weak-force-muon-decay) | 🚧 |
| OW-25 | Weak force: beta decay (n → p) | **Open.** No beta decay simulation exists on the Phase Ledger Law. Simulate beta decay and parity violation. [Evidence](OPENWAVE.md#ow-25-weak-force-beta-decay) | 🚧 |
| OW-26 | Gravity: Newton limit (GEM) | **Partial.** Pure graph balls obey horizon perimeter area law (0.995 at L3) and modular first law (dS/dK = 0.9974). Establish dynamical area contraction, ten-frame Einstein recovery, probe attraction and unfitted G_N. [Evidence](OPENWAVE.md#ow-26-gravity-newton-limit) | 🚧 |
| OW-27 | Gravity: local metric phenomena | **Partial.** 12-pentagon QCA radar fits S2 and S3 equally well (both 0.11151 vs 0.23528 flat 3D) and agrees with correlation ruler (0.97101). Measure optical light bending and clock delay around a localized mass. [Evidence](OPENWAVE.md#ow-27-gravity-local-metric-phenomena) | 🚧 |
| OW-28 | Cosmology: Λ / cosmic acceleration | **Open.** Uses shared Level 202 calculation without Phase Ledger dynamics. Derive horizon scale and cosmic acceleration without a fitted constant. [Evidence](OPENWAVE.md#ow-28-cosmology) | 🚧 |
| OW-29 | EM waves (Maxwell) | **Partial.** Dual-corner circulation propagates 2D E_s ballistically (Gauss err 1.16e-16, refocusing 3.52x -> 7.87x vs 0.0 frozen control). Time transverse EM exchange between separated matter receivers on an interacting sphere. [Evidence](OPENWAVE.md#ow-29-em-waves) | 🚧 |
| OW-30 | Quantum wave equation (Klein-Gordon) | **Partial.** Coherent seam ties propagate ballistically as a finite QCA (RMS ~ t^0.941, 6.61x focus vs 0.0x classical control). Measure massive Klein-Gordon dispersion on interacting composite wavepackets. [Evidence](OPENWAVE.md#ow-30-quantum-wave-equation) | 🚧 |
| OW-31 | Orbital quantization (atomic structure) | **Open.** No atomic orbital spectrum exists on the Phase Ledger Law. Resolve bound atomic orbitals on interacting dynamics. [Evidence](OPENWAVE.md#ow-31-orbital-quantization) | 🚧 |

`python -m model.candidate_laws.phase_ledger.evaluate_law --criterion ID` prints the requirement and the evidence of one row.
