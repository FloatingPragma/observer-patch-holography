# Scorecard of the reciprocal seam v6 candidate law

[The law](README.md) · [Specification](SPEC.md) · [Evaluation data](EVALUATION.json) · [Research](research/README.md) · [OpenWave](openwave/README.md)

Each row grades the reciprocal seam v6 candidate on the five parts of OPH and the 31 published OpenWave criteria. Demonstrated: a theorem or direct v6 checks establish the property on the stated domain. Partial: a proved or measured prototype reading on v6 with a named missing comparison. Open: untested on v6. No result transfers from reciprocal seam v5 by ancestry.

## The cell and the seam rule

These checks run on every evaluation.

| What is checked | Why OPH needs it | Result |
| --- | --- | --- |
| The cell has 12 ports and 30 seams with the incidence of the icosahedron | Twelve ports carry the twelve gauge currents. | Pass. Each holder has twelve ports, thirty internal seams and three exterior gateways. [Evidence](SPEC.md#instruments) |
| Every seam write is a complete quantum operation | The probabilities of every repair add to one. | Pass. All 300 directed primary seam checks form complete Kraus families obtained by restricting the full 1024-dim exterior write to H_7 x H_7. [Evidence](SPEC.md#settling-and-record-writing) |
| The port generator of the cell is Hermitian | Quantum evolution needs real energies and conserved probability. | Pass. The booked one-stock cell generator, the static mouth operator, and the curved-sphere repair Hamiltonian are Hermitian. [Evidence](SPEC.md#settled-screen-hamiltonian) |
| Every coupling joins two ports that share a seam | A cell acts on its neighbours only. | Pass. The booked cell generator couples adjacent ports; sphere settling and coherent repair act strictly across incident seams and dual rings. [Evidence](SPEC.md#settled-screen-hamiltonian) |
| All 60 rotations of the cell preserve the generator | The gauge theorem uses every turn of the cell. | Pass. All sixty proper rotations preserve the booked cell hand. [Evidence](SPEC.md#cell) |
| The first level above the ground level is a triplet | The turns of the cell sort its port patterns into pieces of sizes 1, 3, 3 and 5. | Pass. The booked generator has a triplet at the first gap, which splits into three rates under the static oriented mouth operator. [Evidence](SPEC.md#static-mouth-operator) |
| One local write per gateway covers complete spheres of 20, 80 and 320 cells | The screen is a sphere of many cells. | Pass. One local write per gateway covers all 30, 120 and 480 gateways of the three spheres. [Evidence](../../evaluation/evaluate.py) |
| Every input is declared, and none is a mass, gauge group or space dimension | These come out of the law and are never put in. | Pass. All declared settings carry provenance and frozen numeric values, with no rest scale, symmetry group or background geometry. [Evidence](candidate.py) |

## 1 · A patch is a history

On the settled sphere the patch around an observer holds its history, and surface correlations read as a quantum field in 2+1 dimensions.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| H-BALL | A journal is a ball of contacts | An observer's history is what reached it, one contact per round. | **Demonstrated.** Proved in Lean for every finite contact graph and verified with exact 0-error receipt shells across six update schedules on complete v6 Levels 1 and 2. [Evidence](research/causal_set/README.md) |
| H-SURFACE | Journals are recovered from the surface | A patch of the surface holds the whole history of its observer. | **Partial.** Surface prefix recovery holds for contact graphs. Missing comparison: run multi-observer surface recovery on unified v6 records. [Evidence](../../../paper/executable_observer_construction.pdf) |
| H-FIELD | A patch reads as a quantum field in 2+1 dimensions | The fields of physics are how observers read their histories. | **Partial.** Level 3 observer click histories follow a 2+1D light cone (c = 1.0000, r = 1.00000, 5.15x antipodal focus vs 0.13x on v5 15/16 control), and Dirac multiplets converge at O(4^-L) to 0.018% at L4. Missing comparison: unified interacting histories. [Evidence](research/continuum_records/README.md) |

## 2 · The patches hold a shared world

From surface records observers reconstruct a three-dimensional interior, a shared causal order, and gravity (G1 to G6).

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| W-BALL | Each observer reconstructs a ball around itself | Space is how observers read their records. | **Demonstrated.** 100% of sampled trivalent centers on complete v6 Levels 1-4 force three spatial axes, and inside-out four-coordinate inversion with nested balls rho(v) <= t_a succeeds on 256/256 (L3) and 1,008/1,008 (L4) eligible seven-observer origins. [Evidence](research/desitter_observer/README.md) |
| W-FIELD | Surface channels decode into a 3+1D field | Observers see three dimensions of space while their records lie on a two-dimensional sphere. | **Partial.** Normal-translation bulk decoding on Level 3 distinguishes screen-only 2+1D modes (v_z = 0) from propagating 3+1D bulk particles: stable photon J_0 (v_z = 0.9613 vs 0.9600, r = 0.9990 Coulomb), stable massive spin-1/2 fermion :phi psi: (v_z = 0.7747, r = 0.9915 in k_z), and scalar :phi^2: (v_z = 0.9607). Missing comparison: unified interacting histories. [Evidence](research/continuum_records/README.md) |
| W-ORDER | Who read whose record is one causal order | Observers agree on which event came before which. | **Demonstrated.** Seven observers recover 42/42 masked thresholds and 7/7 withheld X counts on Levels 3-4, satisfy the Hahn-Banach 4D norm bound (+52 on L3, +116 on L4), and embed with 0 causal-order violations into positively curved 4D spacetime (R x S^3 / dS_4) while flat 2+1D (529/785 violations) and flat 3+1D (169/195 violations) fail. [Evidence](research/causal_set/README.md) |
| G1 | Common proper geometry and observer frames | Einstein's equation compares regions of one shared geometry. | **Partial.** Return-pair observer clicks on v6 (exact and N = 200k Bernoulli draws) reconstruct a 3+1D de Sitter static patch with exact (-,+,+,+,+) signature, rank-3 spatial Gram matrix and 120 held-out predictions (err 0.026 at 200k clicks; 0.94 decohered control). Missing comparison: independent physical ruler calibration across moving observers. [Evidence](research/desitter_observer/README.md) |
| G2 | Regional entropy measures the matter stress | Gravity follows from entropy when entropy measures matter. | **Partial.** Observer 0's Level 3 Dirac patch correlation records obey the cosmological horizon perimeter area law (r = 0.9954, peaking at theta = pi/2, 0.0 symmetry diff vs thermal volume control) and modular first law delta S_A / delta <K_A> -> 1.0 with positive relative entropy. Missing comparison: interacting proper-area backreaction at fixed proper volume. [Evidence](research/desitter_observer/README.md) |
| G3 | Independent conservation of the regional matter stress | Energy and momentum are conserved in our world. | **Open.** Conserved regional energy-momentum on v6 interacting records is untested. [Evidence](research/README.md) |
| G4 | Stationary generalized entropy at fixed proper volume | Stationary entropy at fixed volume gives Einstein's equation. | **Open.** Fixed-volume entropy-area stationarity has not been tested on v6. [Evidence](openwave/review/FIELDS.md#ow-26-gravity-newton-limit) |
| G5 | Ten timelike observers and shrinking-ball error control | Ten frames fix all ten components of Einstein's equation. | **Open.** Finite Einstein tower is proved in Lean; ten moving observers on v6 dynamics are untested. [Evidence](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) |
| G6 | Universal coupling and one positive Newton constant | One Newton constant holds for all matter. | **Open.** Independent measurement of Newton's coupling on v6 dynamics is untested. [Evidence](../../../Lean/ObserverPatchHolography/EinsteinBranch/QuantitativeSmallBall.lean) |

## 3 · Layer 1 computes the laws

Each echosahedral cell executes the v6 quantum repair rule on its five-mode exterior code, tangent spinor, and cyclic dual faces.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| FT-SEAM | One fair repair rule | Every settled primary record comes from this repair. | **Demonstrated.** One unified fair CAR seam write on all 1,024 two-cell exterior pairs forms a complete CPTP family (defect 2.22e-16), restricts identically (0.0 diff) to the 49-input primary write across all 300 directed checks on H_7 x H_7, and halts Levels 1-3 cleanly under the monotone integer Lyapunov functional mu = sum_x n_x^2. [Evidence](SPEC.md#settling-and-record-writing) |
| FT-CONFLUENCE | Every order of service gives one history | Shared facts cannot depend on who repairs first. | **Demonstrated.** Complete three-contact spheres on Levels 1-3 halt and settle from uniform random starts (both h7 and full exterior32) with 0 Lyapunov violations, 100% observer 0 reach, and 0 mismatches across six topological schedules; settled-screen evolution is one static symmetric Hamiltonian with zero shared-seam slot ordering ambiguity. [Evidence](research/combined/README.md) |
| FT-LOCAL | No signal without contact | An observer learns of a distant change only through contacts. | **Demonstrated.** All 300 directed primary checks and the full 1,024-dim exterior write are CPTP, the static repair Hamiltonian acts strictly on incident seams and dual faces, and local CPTP seam record-writing on the combined 1,260-dim Level 2 pentagon satisfies exact t=0 spacelike no-signalling (2.78e-17) with causal signal arrival for t > 0. [Evidence](SPEC.md#settled-screen-hamiltonian) |
| FT-BORN | Records obey the quantum rules | Measured frequencies follow the Born rule. | **Demonstrated.** Proved in Lean for every finite quantum system; v6 acts by unitary and CPTP maps on finite cell registers. [Evidence](../../../Lean/EventAlgebra/FiniteBuschGleason.lean) |
| FT-CURRENT | Twelve faithful port answers force su(3) + su(2) + u(1) | The gauge algebra comes out of the twelve-port cell. | **Demonstrated.** Observer click contrasts preserve exact rank 12 and 0.0 cross-block leakage across all 157 booked programs, Spin(2) transport, and oriented cyclic gateway steps; closed loops on 100% of homes (L1-L4) return all 60 A_5 rotations and all 120 2I lifts. [Evidence](research/gauge_forcing/README.md) |
| FT-GLOBAL | Global gauge group | The global group decides which charges can occur. | **Partial.** All six elements of Z_6 act as +I_32 (err 4.78e-15) across v6's full 32-dimensional exterior algebra Lambda^*(C^3 (+) C^2), all 8 color singlets carry integer charge [-1, 0, +1], and electroweak breaking keeps photon and gluons massless. Missing comparison: non-Abelian SU(3) loop selection. [Evidence](research/gauge_forcing/README.md) |
| FT-PAIRS | Paired unlike charges stay distinguishable | Particles are differences that comparisons keep finding. | **Partial.** On the Level 2 nine-cell pentagon+hexagon patch, cyclic plaquettes split flux 50/50 and raise far-side reach 8.0x to 13.5x over v5's acyclic tree while enabling neutral radiation. Missing comparison: long-duration survival on an open interacting sphere. [Evidence](research/plaquettes/README.md) |
| FT-MATTER | Which excitation is which particle | Quarks, leptons, gauge bosons and Higgs make up the matter of our world. | **Partial.** The unified static law at frozen couplings (r=1, mu_0=1.25, g_0=1, lambda_cyc=1) establishes spin-1/2 Dirac multiplets, dynamical pairing (<sigma_3^2> = 0.972 on the combined 1,260-dim pentagon), M_W^2/M_Z^2 = 5/8 with massless photon/gluons, linear SU(3) string V(d) = (2/3) g_0^2 d with baryon binding (+0.360) and pure-fermion 3f bulk continuum, and 320/320 cells with 3 static H_mouth family rates and parity-odd J_CP. Missing comparison: full-sphere non-Abelian simulation and quantitative mass ratios. [Evidence](research/combined/README.md) |

## 4 · Layer 2 lives in that world

Composite observers are patches of many cells executing the same interface.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| PATCH-OBSERVER | A patch of observers is an observer | A composite observer has one history, like a cell. | **Demonstrated.** Proved in Lean for every finite contact graph. [Evidence](../../../Lean/Geometry/PatchObserver.lean) |

## 5 · The loop closes

The self-reference hypothesis identifies our universe with the level 202 echosahedral sphere.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| SIZE-202 | The level 202 sphere and the observed vacuum | The size of the sphere sets the cosmological constant that observers measure. | **Partial.** Shared screen-size calculation gives Lambda = 1.0708e-52 m^-2 with supplied cell area and horizon reading; level 202 is chosen from data and sits 4.3 sigma low against galaxy-distance fits. [Evidence](../../cosmology.py) |

## OpenWave empirical criteria

The 31 published OpenWave criteria read strictly on reciprocal seam v6. No result transfers from v5 by ancestry. All expected upstream marks stay at 🚧 until unified interacting runs and A6 choice-ledger audits complete.

0 demonstrated, 10 partial and 21 open of 31. Forecast: 31 without credit (🚧). Only the OpenWave maintainers award marks.

| Row | Criterion | Assessment | Expected |
| --- | --- | --- | --- |
| OW-01 | Charge quantization | **Open.** Charge balance uses declared third-integer entries and exact l=0 Ward conservation (8.34e-28). Exclude separated half-charges on unified interacting dynamics. [Evidence](openwave/review/PARTICLES.md#ow-01-charge-quantization) | 🚧 |
| OW-02 | Electron rest energy (mass) | **Open.** Load-evening Fock pairing generates M/Lambda_UV = 0.00734 on Level 3. Select a localized interacting state, anchor 511 keV and test a held-out scale and additivity. [Evidence](openwave/review/PARTICLES.md#ow-02-electron-rest-energy) | 🚧 |
| OW-03 | de Broglie clock (Zitterbewegung) | **Open.** Parity-paired Dirac modes follow E = sqrt(E_k^2 + M^2). Measure a self-starting, frequency-rigid clock on observer records. [Evidence](openwave/review/PARTICLES.md#ow-03-de-broglie-clock) | 🚧 |
| OW-04 | Particle stability (Derrick escape) | **Open.** Cyclic plaquettes deconfine pairs across a Level 2 nine-cell patch. Demonstrate persistent localized motion on an open moving exterior under unified v6 dynamics. [Evidence](openwave/review/PARTICLES.md#ow-04-particle-stability) | 🚧 |
| OW-05 | Magnetic moment μ (g ≈ 2, magnetostatics) | **Open.** Spin-1/2 transport and cyclic magnetic plaquettes are tested separately. Measure magnetic dipole precession and g ~ 2 on coupled interacting records. [Evidence](openwave/review/PARTICLES.md#ow-05-magnetic-moment) | 🚧 |
| OW-06 | Angular momentum J (spin ℏ/2) | **Partial.** Voronoi Spin(2) Wilson-Dirac reproduces S^2 spin-1/2 multiplets to 0.018% on Level 4 while controls fail. Measure operational hbar/2 transfer along three axes on interacting records. [Evidence](openwave/review/PARTICLES.md#ow-06-angular-momentum) | 🚧 |
| OW-07 | Spin-½ statistics (720° double cover) | **Partial.** Exact SU(2) transport satisfies Spin(2) face holonomy and Gauss-Bonnet to 5.51e-14 on Levels 1-4. Measure 360-degree sign inversion and 720-degree return via interferometric observer records. [Evidence](openwave/review/PARTICLES.md#ow-07-spin-half-statistics) | 🚧 |
| OW-08 | Antimatter + annihilation | **Open.** The Dirac sea holds symmetric positive and negative charge-conjugate branches. Demonstrate dynamical pair annihilation into neutral radiation with full charge and energy accounting. [Evidence](openwave/review/PARTICLES.md#ow-08-antimatter-and-annihilation) | 🚧 |
| OW-09 | Neutrinos (neutral states) | **Open.** The fifth mode of C^3 (+) C^2 has Q = 0 and stays neutral after electroweak breaking. Link neutral arrivals to a timed weak decay and bound the mass on observer records. [Evidence](openwave/review/PARTICLES.md#ow-09-neutrinos) | 🚧 |
| OW-10 | Neutrino oscillations (PMNS) | **Partial.** Static Hermitian H_mouth (lambda_cyc = 1) splits 320/320 Level 2 cells into 3 rates with parity-odd J_CP = +-0.0369 on equilateral cells while T-even controls give zero. Derive quantitative PMNS mixing angles and oscillation probabilities on propagating states. [Evidence](openwave/review/PARTICLES.md#ow-10-neutrino-oscillations) | 🚧 |
| OW-11 | Lepton mass spectrum (μ, τ) | **Partial.** Static Hermitian H_mouth (lambda_cyc = 1) lifts prop:cyclic's two-rate limit on 320/320 Level 2 cells without breaking SU(3) or SO(3). Derive quantitative electron, muon and tau mass ratios from full-sphere dynamics. [Evidence](openwave/review/PARTICLES.md#ow-11-lepton-mass-spectrum) | 🚧 |
| OW-12 | Quarks | **Open.** The C^3 triplet carries declared color and fractional hypercharge with zero gluon Meissner mass. Derive fractional charge confinement and quark scattering from interacting SU(3) dynamics. [Evidence](openwave/review/PARTICLES.md#ow-12-quarks) | 🚧 |
| OW-13 | Baryons: bound state (p, n) | **Partial.** At g_0 = 1.0, exact two-cell SU(3) seam flux binds color-singlet baryons (+0.360) and pure-fermion 3f baryons decode a 3+1D bulk continuum (7.23x broadening). Simulate multi-plaquette SU(3) baryon binding under physical separation. [Evidence](openwave/review/PARTICLES.md#ow-13-baryons-bound-state) | 🚧 |
| OW-14 | Baryons: mass ordering + charge profile | **Open.** No baryon charge profile or nucleon mass ordering exists on v6. Compute proton and neutron charge profiles and mass ordering on interacting dynamics. [Evidence](openwave/review/PARTICLES.md#ow-14-baryons-mass-ordering-and-charge-profile) | 🚧 |
| OW-15 | Baryons: exact masses | **Open.** No nucleon rest-mass calculation exists on v6. Isolate proton and neutron rest masses in MeV from unified dynamics. [Evidence](openwave/review/PARTICLES.md#ow-15-baryons-exact-masses) | 🚧 |
| OW-16 | Deuteron (binding + quadrupole) | **Open.** No two-baryon bound-state calculation exists on v6. Measure deuteron binding energy and quadrupole moment. [Evidence](openwave/review/PARTICLES.md#ow-16-deuteron) | 🚧 |
| OW-17 | Nuclear structure (levels, halos) | **Open.** No nuclear spectrum or halo timing exists on v6. Compare nuclear level structure and halo timing against a compact control. [Evidence](openwave/review/PARTICLES.md#ow-17-nuclear-structure) | 🚧 |
| OW-18 | Mesons (π, K) | **Open.** Composite scalar pairing modes have not been simulated dynamically as mesons. Distinguish pion and kaon states and decay products on interacting dynamics. [Evidence](openwave/review/PARTICLES.md#ow-18-mesons) | 🚧 |
| OW-19 | Dark matter candidate | **Open.** No neutral dark-matter state or unfitted excess-gravity profile has been computed on v6. Derive either a stable neutral massive state or unfitted galactic excess gravity. [Evidence](openwave/review/FIELDS.md#ow-19-dark-matter-candidate) | 🚧 |
| OW-20 | Electric force (Coulomb 1/r, electrostatics) | **Partial.** Normal-translation decoding of J_0 on Levels 2-3 matches 3+1D Coulomb 1/r at r = 0.9990 with chi/k ~ 1/16, while m=2 yields Yukawa screening. Measure static work at withheld distances with independent rulers and unfitted coupling strength. [Evidence](openwave/review/FIELDS.md#ow-20-electric-force) | 🚧 |
| OW-21 | Lorentz covariance (+ Coulomb = EM) | **Open.** Static-sphere Dirac and composite modes satisfy relativistic dispersion. Compare clocks, lengths and fields across observers in relative motion. [Evidence](openwave/review/FIELDS.md#ow-21-lorentz-covariance) | 🚧 |
| OW-22 | Strong force: confinement | **Partial.** At g_0 = 1.0, SU(3) seam flux gives exact linear confinement V(d) = (2/3) g_0^2 d (r = 1.000) while U(1)_em plaquettes stay deconfined (<cos Phi_em> = 0.782). Measure multi-plaquette non-Abelian SU(3) color separation work and string tension in GeV/fm against a screened control. [Evidence](openwave/review/FIELDS.md#ow-22-strong-force-confinement) | 🚧 |
| OW-23 | Running coupling | **Open.** Omitting the cubic Gaussianizer preserves finite-patch connected three-point couplings. Measure scale-dependent running of an interacting coupling across probe scales. [Evidence](openwave/review/FIELDS.md#ow-23-running-coupling) | 🚧 |
| OW-24 | Weak force: muon decay | **Partial.** Electroweak Meissner analysis on C^3 (+) C^2 keeps photon and gluon massless while giving M_W^2/M_Z^2 = 5/8 and rho = 1.000. Simulate real-time muon decay with lifetime and coincident decay products. [Evidence](openwave/review/FIELDS.md#ow-24-weak-force-muon-decay) | 🚧 |
| OW-25 | Weak force: beta decay (n → p) | **Open.** Split-doublet breaking keeps photon and gluon massless and gives Delta rho = +0.0718. Simulate neutron beta decay products and parity-violating spin asymmetry. [Evidence](openwave/review/FIELDS.md#ow-25-weak-force-beta-decay) | 🚧 |
| OW-26 | Gravity: Newton limit (GEM) | **Open.** No regional entropy-area survey or radar gravity tracking has been run on v6. Establish free radar tracking and unfitted inverse-square attraction. [Evidence](openwave/review/FIELDS.md#ow-26-gravity-newton-limit) | 🚧 |
| OW-27 | Gravity: local metric phenomena | **Open.** No optical bending or clock-delay comparison has been run on v6. Establish light bending and gravitational time dilation in one calibrated geometry. [Evidence](openwave/review/FIELDS.md#ow-27-gravity-local-metric-phenomena) | 🚧 |
| OW-28 | Cosmology: Λ / cosmic acceleration | **Open.** Screen-size cosmology uses the shared Level 202 calculation without v6 dynamics. Establish a horizon scale independently and predict cosmic acceleration without a fitted constant. [Evidence](openwave/review/FIELDS.md#ow-28-cosmology) | 🚧 |
| OW-29 | EM waves (Maxwell) | **Partial.** J_0 matches 3+1D Maxwell E_z spectral weight within 0.7% on Level 3, and cyclic plaquettes radiate coherent neutral flux across a Level 2 seam while beta=0 radiates zero. Time transverse electromagnetic wave propagation between separated receivers. [Evidence](openwave/review/FIELDS.md#ow-29-em-waves) | 🚧 |
| OW-30 | Quantum wave equation (Klein-Gordon) | **Partial.** Composite :phi psi: decodes massive 3+1D dispersion linear in k_z = sqrt(q^2 - M^2) (r = 0.9915) on Level 3 while bare single-cell psi stays flat. Measure interacting wave-packet dispersion with an independent observer clock. [Evidence](openwave/review/FIELDS.md#ow-30-quantum-wave-equation) | 🚧 |
| OW-31 | Orbital quantization (atomic structure) | **Open.** No bound-state atomic orbital spectrum has been computed on v6. Resolve three bound orbitals and predict a withheld level spacing. [Evidence](openwave/review/FIELDS.md#ow-31-orbital-quantization) | 🚧 |

`python -m model.candidate_laws.reciprocal_seam_v6.evaluate_law --criterion ID` prints the requirement and the evidence of one row.
