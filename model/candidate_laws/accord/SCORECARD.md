# Scorecard of Accord

[The law](README.md) · [Experiments](openwave/README.md) · [Evaluation data](EVALUATION.json) · [Assessment](assessment.json)

Observer 0 can follow a double from 6 through 27 moves. It disappears at a meeting with the vacancy from 4. The axis used at a transfer changes the next movement probability at a fixed detector setting. Reversing the load sign leaves it unchanged. [Track](openwave/TRACKS.md) · [Next move](openwave/ONWARD.md) · [Clock controls](GRAVITY.md).

## Checks on the executable and records

A passing check reproduces the result, including any null finding.

| What is checked | Why OPH needs it | Result |
| --- | --- | --- |
| Declared inputs | Separate choices from predictions. | Pass. All declared inputs pass the provenance and forbidden-input checks. |
| Observer 0 and the shared load history | Both endpoints must agree on contacts and ticks across allowed replay orders. | Pass. Regenerated 1,710 contacts. Both replay orders agree on all 20 pages. Observer 0 recorded 72 ticks in 171 questions. A conflicting answer fails. [Evidence](observer0.json.gz) |
| Both answers on all twelve axes | Every input needs normalized probabilities and a positive chance of either answer. | Pass. Two gate constructions agree. The minimum probabilities over all inputs and axes are 0.31704 for wait and 0.40552 for tick. [Evidence](emission.json) |
| Memory after a load transfer | Compare the next recorded answers with leaving the memory behind or resetting it. | Pass. Transferred memory gains 46.22 nats over fixed and 16.70 over reset overall. Reset leads by 0.30 at 0. Complementing loads preserves the scores. [Evidence](audit.json) |
| Direction labels across transfers | Changing a frame throughout a history and changing it at each handoff test different claims. | Pass. Shared predictions gain 10.03 nats over prices and 6.82 over turning the chart at each move. Constant turns of whole histories preserve probabilities within 1e-10. [Evidence](axes.json) |
| Do different clocks agree? | A common slowing must survive changing the clock on the same source comparison. | Pass. Separate two- and four-hand clocks at g = 1/32 give opposite slopes for j = 1 (-0.03332, +0.00445). Both slopes are negative for j = 2. [Evidence](unit.json) |
| Price forecasts without directions | A simpler reader can use the opening price and earlier signs to predict ticks. | Pass. With directions hidden, the two shared slopes per expected cost are -0.04262 and -0.01937. The priors use the supplied opening and earlier answers. [Evidence](prices.json) |
| Matched contacts and publication | Separate the partial order from the propagation of completed journals. | Pass. The shared order leaves 39,112 contact pairs unordered. All 180 two-home page comparisons agree. [Evidence](HISTORY.md) |
| Following each signed load | Can another holder identify what survived a transfer? | Pass. The longest track has 27 moves in 172 holder questions. All 20 opening signs disappear. [Evidence](openwave/TRACKS.md) |
| A second move after transfer | Distinguish a carried direction from a preference for a spatial heading or charge sign. | Pass. Across 48 comparisons the next move has probability 0.167966 or 0.155478 according to probe axis. Both load signs agree. [Evidence](openwave/ONWARD.md) |

## 1 · A patch is a history

Observer 0 receives completed journals from all 20 homes. Publication begins after the supplied settlement test.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| H-BALL | A journal is a ball of contacts | An observer's history is what reached it, one contact per round. | **Partial** All 400 page arrivals match graph distances after publication starts. The stop is supplied globally. A local completion test remains open. [Evidence](HISTORY.md) |
| H-SURFACE | Journals are recovered from the surface | A patch of the surface holds the whole history of its observer. | **Partial** The neighbours recover every shared question. The terminal cost at 0 still has two possible outcomes before local publication. [Evidence](HISTORY.md) |
| H-FIELD | A patch reads as a quantum field in 2+1 dimensions | The fields of physics are how observers read their histories. | **Open** One finite sphere supplies a directional response. No family of scaled field readings has been established. [Evidence](openwave/README.md) |

## 2 · The patches hold a shared world

The two copies of each question constrain local order. A tick counts a positive response at one endpoint.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| W-BALL | Each observer reconstructs a ball around itself | Space is how observers read their records. | **Open** Publication gives hop counts. A radial ruler, nested three-dimensional positions and frame shifts remain open. [Evidence](HISTORY.md) |
| W-FIELD | Surface channels decode into a 3+1D field | Observers see three dimensions of space while their records lie on a two-dimensional sphere. | **Open** Two signed probe outcomes do not establish independent field channels or a bulk reconstruction. [Evidence](openwave/README.md) |
| W-ORDER | Who read whose record is one causal order | Observers agree on which event came before which. | **Demonstrated** The delivered copies fix a partial order on 1,710 shared events. They leave 39,112 event pairs unordered. [Evidence](HISTORY.md) |
| G1 | Common proper geometry and observer frames | Einstein's equation compares regions of one shared geometry. | **Open** The two auxiliary clock responses have opposite signs for one source sector. Neither a common lapse nor physical ranges have been measured. [Evidence](GRAVITY.md) |
| G2 | Regional entropy measures the matter stress | Gravity follows from entropy when entropy measures matter. | **Open** The conditional area calculation assumes a stress and region. The probe cost has no calibration as a regional entropy change. [Evidence](GRAVITY.md) |
| G3 | Independent conservation of the regional matter stress | Energy and momentum are conserved in our world. | **Open** A change in work and a change in proper density require a volume comparison. A conserved regional energy and momentum record remains open. [Evidence](WORK.md) |
| G4 | Stationary generalized entropy at fixed proper volume | Stationary entropy at fixed volume gives Einstein's equation. | **Open** A fixed-volume area relation is assumed. Independent entropy and area variations on the same small regions remain open. [Evidence](GRAVITY.md) |
| G5 | Ten timelike observers and shrinking-ball error control | Ten frames fix all ten components of Einstein's equation. | **Open** Different internal clock probes supply no ten calibrated timelike directions or shrinking regions. [Evidence](GRAVITY.md) |
| G6 | Universal coupling and one positive Newton constant | One Newton constant holds for all matter. | **Open** One auxiliary clock reverses the shift. A common gravitational normalization for independently measured sources remains open. [Evidence](GRAVITY.md) |

## 3 · Layer 1 computes the laws

Each endpoint measures a fresh two-hand probe. Its conditional memory travels exactly when the load changes.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| FT-SEAM | One fair repair rule | Every settled record and fair recorded tie must come from the same comparison. | **Demonstrated** Complete endpoint effects, conditional exchange and a fair odd remainder preserve total load and give two copies of each record. [Evidence](HISTORY.md) |
| FT-CONFLUENCE | Every order of service gives one history | Shared facts cannot depend on who repairs first. | **Partial** Disjoint questions commute. Two priorities replay the same partial order. A different order of overlapping questions may change the history. [Evidence](HISTORY.md) |
| FT-LOCAL | No signal without contact | An observer learns of a distant change only through contacts. | **Demonstrated** A complete contact leaves the unconditioned marginal of a disjoint memory unchanged. This claim concerns local contacts before the global stopping test. [Evidence](HISTORY.md) |
| FT-BORN | Records obey the quantum rules | Measured frequencies follow the Born rule. | **Partial** Both Kraus families reproduce the recorded trace predictions. The trace rule is supplied and the probe instrument need not be a sharp projection on the memory. [Evidence](HISTORY.md) |
| FT-CURRENT | Twelve faithful port answers force su(3) + su(2) + u(1) | The gauge algebra comes out of the twelve-port cell. | **Open** The receiving home resolves two classes of probe directions. Twelve faithful reversible operations and closure of their current algebra remain open. [Evidence](openwave/ONWARD.md) |
| FT-GLOBAL | Global gauge group | The global group decides which charges can occur. | **Open** The signed load and the axis label do not fix an absolute electric reference or a global group. [Evidence](openwave/README.md) |
| FT-PAIRS | Paired unlike charges stay distinguishable | Particles are differences that comparisons keep finding. | **Partial** Both signs move through ordinary contacts and are followed to ten joint cancellations. Electric identity and persistence outside these tracks remain open. [Evidence](openwave/TRACKS.md) |
| FT-MATTER | Which excitation is which particle | Quarks, leptons, gauge bosons and Higgs make up the matter of our world. | **Open** The supplied spin label survives an exchange but also survives disappearance of the signed load. No particle species is established. [Evidence](openwave/TRACKS.md) |

## 4 · Layer 2 lives in that world

Compare pooled pages at neighbouring homes under the registered publication rule.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| PATCH-OBSERVER | A patch of observers is an observer | A composite observer has one history, like a cell. | **Demonstrated** For 30 adjacent pairs at six publication versions, pooled pages equal the union of contact balls and agree on every overlap. [Evidence](HISTORY.md) |

## 5 · The loop closes

The archived preparation is the complete L0 federation.

| Row | Requirement | Why OPH needs it | Assessment |
| --- | --- | --- | --- |
| SIZE-202 | The level 202 sphere and the observed vacuum | The size of the sphere sets the cosmological constant that observers measure. | **Open** Only L0 is tested. Cosmological scale, horizon and acceleration are uncalibrated. [Evidence](GRAVITY.md) |

## OpenWave empirical criteria

The assessment uses the [published criteria](https://github.com/openwave-labs/openwave/blob/944d755a9b2a38468f153804d21141eee404ecfe/MODELS.md#L98) on Accord alone. A passing replay does not award credit. Interval Echo remains the OpenWave pin.

0 demonstrated, 1 partial and 30 open of 31. Only the OpenWave maintainers award marks.

| Row | Criterion | Assessment | Expected |
| --- | --- | --- | --- |
| OW-01 | Charge quantization | **Open** The transported sign can be reversed without changing the next two clock statistics. The integer load is declared. An electric unit and exclusion of a half-charge split are open. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-02 | Electron rest energy (mass) | **Open** A distinguishable load travels between homes. The star cost changes on contact. An independently measured rest energy and a second prediction after fixing 511 keV are missing. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-03 | de Broglie clock (Zitterbewegung) | **Open** The first mark on a transferred memory alters the next tick probability. A self-starting, rigid beat at the independently calibrated rest energy divided by ℏ remains open. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-04 | Particle stability (Derrick escape) | **Partial** A double moves 27 times before cancellation. Its 172 holder answers favour transferred memory over fixed and reset controls. The longest track was selected retrospectively. All opening deviations disappear by settlement. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-05 | Magnetic moment μ (g ≈ 2, magnetostatics) | **Open** Earlier probe directions affect later marks. A static dipole, Larmor response and common normalization giving g near two remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-06 | Angular momentum J (spin ℏ/2) | **Open** Parallel and opposite axes give equal next-tick probabilities in the marked transfer. The conserved target spin label does not identify an electron or establish angular momentum ℏ/2. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-07 | Spin-½ statistics (720° double cover) | **Open** Turning a chart at each transfer affects the clock predictions. There is no measured relative minus sign under full rotation or exchange, or selected half-turn against a polar control. [Evidence](openwave/README.md) | 🚧 |
| OW-08 | Antimatter + annihilation | **Open** Ten vacancy and double pairs disappear. Fifteen accepted like pairs keep their loads. Balancing fixes this outcome. Independent released energy, conjugate electric identity and radiation channels are missing. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-09 | Neutrinos (neutral states) | **Open** A memory can continue after a signed pair disappears. No neutral, light outgoing excitation with an independent detector has been identified. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-10 | Neutrino oscillations (PMNS) | **Open** Two opening spin sectors are labelled by preparation. Three distinguishable flavours, transitions at calibrated baselines and mixing angles remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-11 | Lepton mass spectrum (μ, τ) | **Open** The opening cost and spin classes are supplied. Three charged minima and measured mass ratios of 1 to 207 to 3477 remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-12 | Quarks | **Open** The tick instrument is insensitive to a sign reversal in the transfer test. A calibrated fractional charge on a constituent and a whole-charge reference are missing. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-13 | Baryons: bound state (p, n) | **Open** Tracks can meet or pass through equal-load encounters. No stable bound triple of identified quarks or dissociation control has been found. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-14 | Baryons: mass ordering + charge profile | **Open** The archive records contacts and load transfers. Neutron and proton identification, their mass ordering and a radial charge profile remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-15 | Baryons: exact masses | **Open** Star costs label the memory. Two calibrated baryon rest energies of 938.3 and 939.6 MeV remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-16 | Deuteron (binding + quadrupole) | **Open** The probes record orientation. A bound proton and neutron, a mass deficit and an electric quadrupole remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-17 | Nuclear structure (levels, halos) | **Open** The ten opening pairs eventually disappear. Nuclear levels, a binding curve and halo lifetimes remain open. [Evidence](openwave/README.md) | 🚧 |
| OW-18 | Mesons (π, K) | **Open** Strict encounters remove opposite signs. Pion and kaon tags and the products of a strange decay remain unidentified. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-19 | Dark matter candidate | **Open** Local cost predicts a change in mark probabilities. Neither a neutral massive particle nor an unfitted excess gravity profile predicting motion and light has been established. [Evidence](GRAVITY.md) | 🚧 |
| OW-20 | Electric force (Coulomb 1/r, electrostatics) | **Open** Changing the sign of the arriving load leaves the next tick and movement predictions unchanged in a matched test. Static work at charge e, a ranged inverse-distance law and independent strength remain open. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-21 | Lorentz covariance (+ Coulomb = EM) | **Open** Changing the probe can reverse a clock shift. Moving frames, contraction, a common limiting speed and frame independence remain open. [Evidence](GRAVITY.md) | 🚧 |
| OW-22 | Strong force: confinement | **Open** A transfer moves the conditional memory. There is no calibrated reversible separation work for colour charges or linear slope near 1 GeV/fm. [Evidence](openwave/README.md) | 🚧 |
| OW-23 | Running coupling | **Open** Probe orientation alone changes the next movement rate. A varying coupling at independently measured scales and its onset remain open. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-24 | Weak force: muon decay | **Open** The archived endings are pair cancellations. A muon parent, electron and neutral products measured together remain open. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-25 | Weak force: beta decay (n → p) | **Open** Opposite signs turn into singles by the balance rule. Neutron and proton tags, electron and neutral records and parity violation remain open. [Evidence](openwave/TRACKS.md) | 🚧 |
| OW-26 | Gravity: Newton limit (GEM) | **Open** A weak auxiliary clock calculation gives one conditional curvature response. Independent stress, calibrated motion under inverse-square attraction and a common strength remain open. [Evidence](GRAVITY.md) | 🚧 |
| OW-27 | Gravity: local metric phenomena | **Open** The two auxiliary clocks shift in opposite directions for the first spin sector. Common gravitational time dilation, light bending or propagation delay at known range remain open. [Evidence](GRAVITY.md) | 🚧 |
| OW-28 | Cosmology: Λ / cosmic acceleration | **Open** The proposed curvature relation takes a background radius as input. An independently calibrated expansion history and an unfitted cosmological acceleration remain open. [Evidence](GRAVITY.md) | 🚧 |
| OW-29 | EM waves (Maxwell) | **Open** After settlement the memory at each single stays at its home. No transverse propagation at a measured common speed or Maxwell limit has been established. [Evidence](openwave/README.md) | 🚧 |
| OW-30 | Quantum wave equation (Klein-Gordon) | **Open** The measured directional response varies with the fresh probe axis. Independent frequency, wavelength and inertial mass on one free mode are needed for the massive dispersion law. [Evidence](openwave/ONWARD.md) | 🚧 |
| OW-31 | Orbital quantization (atomic structure) | **Open** Finite star costs and terminal readings are available. A binding potential, radial standing waves and hydrogen-like spectral lines remain open. [Evidence](openwave/README.md) | 🚧 |

`python -m model.candidate_laws.accord.evaluate_law --criterion ID` prints the requirement and the evidence of one row.
