/* Readout names and interpretations for the published experiments. Counts come from catalogue.json. */
export const families = [
  "Gauge bosons",
  "Scalar boson",
  "Charged leptons",
  "Active neutrinos",
  "Quarks",
  "Composite nucleons",
];
export const order = [
  "photon",
  "gluon",
  "W",
  "Z",
  "H",
  "e",
  "mu",
  "tau",
  "nu-e",
  "nu-mu",
  "nu-tau",
  "u",
  "d",
  "c",
  "s",
  "t",
  "b",
  "proton",
  "neutron",
];
export const symbols = {
  photon: "γ",
  gluon: "g",
  W: "W±",
  Z: "Z",
  H: "H",
  e: "e⁻",
  mu: "μ⁻",
  tau: "τ⁻",
  "nu-e": "νₑ",
  "nu-mu": "νμ",
  "nu-tau": "ντ",
  u: "u",
  d: "d",
  c: "c",
  s: "s",
  t: "t",
  b: "b",
  neutron: "n",
  proton: "p",
};
export const generation = {
  e: 1,
  mu: 2,
  tau: 3,
  "nu-e": 1,
  "nu-mu": 2,
  "nu-tau": 3,
  u: 1,
  d: 1,
  c: 2,
  s: 2,
  t: 3,
  b: 3,
};
export const targetTests = {
  photon:
    "Detect the same polarization through a distant electric current and measure transverse propagation with a massless dispersion relation.",
  gluon:
    "Resolve noncommuting colour currents and their interaction in colour-singlet production or scattering. Test the massless gauge-field description through these observables.",
  W: "Measure opposite electric-charge transfers at a weak vertex and a common massive spin-one resonance in the two channels.",
  Z: "Measure a neutral spin-one resonance and the relative chiral responses proportional to T₃ − sin²θW Q across calibrated currents.",
  H: "Resolve a propagating spin-zero resonance with consistent production and decay couplings on the calibrated scalar sector.",
  e: "Measure the sign of a stable electric track, spin one half, fermionic exchange and an independently calibrated electron rest mass on the same carrier.",
  mu: "Resolve a heavier charged rest line, a decay time and the associated electron and neutral daughters of muon decay.",
  tau: "Resolve the heavy charged rest line, lifetime and tau-tagged weak decay products.",
  "nu-e":
    "Tag an electron or positron at charged-current production and detection. Compare the neutral signal across flight baselines and energies.",
  "nu-mu":
    "Associate the travelling neutral record with a muon or antimuon at charged-current vertices and compare its energy and baseline dependence.",
  "nu-tau":
    "Associate the travelling neutral record with a tau or antitau at charged-current vertices and compare its energy and baseline dependence.",
  u: "Calibrate the fractional electric response and identify a light up–down charged-current transition inside colour-singlet events.",
  d: "Calibrate the fractional electric response and identify the light down partner of the up quark in a weak charged current.",
  c: "Identify a charm-tagged hadron and its flavour-changing decay using the same constituent readout.",
  s: "Identify a strangeness-changing transition in a hadron that carries the recorded constituent.",
  t: "Measure a heavy production line and its W and bottom decay products.",
  b: "Identify a bottom-tagged colour-singlet hadron and its weak decay.",
  neutron:
    "Measure a bound spin-half neutral baryon, its magnetic response, and the proton, electron and antineutrino channels in free beta decay.",
  proton:
    "Measure positive electric flux, spin one half and a stable bound mass against separated constituents.",
};

export const readouts = [
  {
    id: "boundary",
    name: "Boundary-induced polarization",
    group: "Sphere formation",
    symbol: "Δ",
    short: "A previously quiet interior port gains a shared polarization reading.",
    what: "Both readers first find all twelve sector labels equal to zero. Following active gateway service and a second internal sweep, they independently detect a change of polarization at an interior port.",
    control:
      "Holding the gateway turn in a paired replay with the same random draws leaves the example interior port quiet. The sphere counts cover all initially all-zero cells of the selected level.",
    reach:
      "This identifies a boundary-induced internal excitation in the registered sphere experiment. The measurement records local detector changes. A species or transported polarization requires a detector sensitive to that information.",
    shapes: ["000000000000"],
    targets: [],
    sources: ["formation", "activation", "intervention"],
  },
  {
    id: "marks",
    name: "Sector excess and vacancy",
    group: "Sector records",
    symbol: "±",
    short: "An address retains an extra mark or a vacancy relative to the material.",
    what: "On an otherwise uniform preparation, the two readers locate a single excess of +1 or a vacancy of −1. The mark stays at its original port after 150 native services. The uniform material fixes the counting reference.",
    control:
      "Native service on a tested seam gave zero transfers in 65,536 trials. A quarter-SWAP control gave 16,381 transfers on the same address comparison.",
    reach:
      "The signed counts identify stationary material defects. Their electric charge requires a current calibration. A local internal excitation can share the same address.",
    shapes: ["100000000000", "111111111110"],
    targets: [],
    sources: ["observer", "survey", "particles", "pairs"],
  },
  {
    id: "effort",
    name: "Repair effort at one minority port",
    group: "Sphere formation",
    symbol: "K",
    short:
      "An isolated mark and an isolated vacancy have the same distribution of active repairs and different polarization readings.",
    what: "Observers count negative public AB comparison signs on the five seams incident on a minority port. Each negative sign selects a nonzero turn. At the end of the internal sweep, two readers test departure from the original polarization on separate copies.",
    control:
      "All five neighbours have the opposite sector, so each booking has negative-sign probability one half on either material. Holding the rotations while keeping these sign probabilities leaves both readers quiet.",
    reach:
      "The signed sector, port and ordered repair history predict these detector rates. To measure mass, an observer also needs an independent dispersion, recoil or formation-energy reading and a common clock.",
    shapes: ["100000000000", "111111111110"],
    targets: [],
    sources: ["effort", "activity", "angular_cost", "formation"],
  },
  {
    id: "multiple",
    name: "Several protected marks",
    group: "Sector records",
    symbol: "d",
    short: "Joint port readings retain a pattern and distinguish separations.",
    what: "Two marks in a cell can occupy 30 adjacent pairs, 30 pairs separated by two seams, or 6 antipodal pairs. Charted readers distinguish these separations and recover the registered words.",
    control:
      "A complete word resolves all 96 rotation classes. With hidden orientation, some classes agree on every small aperture through a finite aperture width. The geometry records give the resolving width for each representative.",
    reach:
      "Separation and multiplicity are recorded properties of a defect pattern. Binding energy and a common propagating particle need their own readouts.",
    shapes: ["110000000000", "101000000000", "011000000000"],
    targets: [],
    sources: ["shapes", "pairs", "patterns"],
  },
  {
    id: "local",
    name: "Localized internal excitation",
    group: "Prepared sources",
    symbol: "ρ",
    short: "Purity and five seam readings identify the same disturbed port.",
    what: "The source-off lot and blind lot S13 both read 000000000000. One observer locates excess purity at port 4. The other finds excess mismatch on the five seams meeting there. Both recover the address after 150 native services.",
    control:
      "The two S13 mismatch estimates after service are 0.6650 and 0.6675. Their simultaneous intervals are [0.6535, 0.6766] and [0.6560, 0.6791]. Two weak preparations at the survey resolution remain unresolved.",
    reach:
      "A sector word can conceal a measurable internal disturbance. Its readings support a local excitation and give an independent way to look for one in sphere cells.",
    shapes: ["000000000000"],
    targets: [],
    sources: ["observer", "survey"],
  },
  {
    id: "polar",
    name: "Circular polarization",
    group: "Prepared sources",
    symbol: "±",
    short: "A directed local analyzer separates two circular launches.",
    what: "A directed reference distinguishes opposite circular preparations in one triplet. A diagonal linear analyzer also resolves the phase of a linear launch after a clocked turn. On the tested real reference material, both circular launches give the same distribution of public bookings.",
    control:
      "The sign is recoverable at the source. After two native sweeps a distant port has equal click probability for the two signs. A stationary internal polarization accounts for that comparison.",
    reach:
      "These records supply the polarization part of a photon hypothesis. The detector must also identify a travelling transverse electromagnetic response or a theorem that implies it on this preparation.",
    shapes: ["000000000000"],
    targets: ["photon"],
    sources: ["particles", "modes", "polarization", "gauge_bosons"],
  },
  {
    id: "axes",
    name: "Internal tag transitions",
    group: "Prepared sources",
    symbol: "x/y",
    short: "A clocked turn changes internal tags inside one retained sector.",
    what: "Both observers count x-to-y and y-to-x transitions in their own calibrated internal frames after an accepted tick. The same protocol reads a stationary axial spectator. Three local axis tags allow an additional flavour-mixing comparison.",
    control:
      "The axial spectator and the zero-contrast transition bank give zero x/y signal in their control channels. Real rotations inside a triplet explain the measured tag changes.",
    reach:
      "Tag changes supply charged-vector, neutral-vector and neutrino probes. Electric charge transfer, a neutral-current resonance and lepton-tagged flavour are distinct measurements.",
    shapes: [],
    targets: ["W", "Z", "nu-e", "nu-mu", "nu-tau"],
    sources: ["particles", "assignments", "gauge_bosons", "neutrinos", "law"],
  },
  {
    id: "scalar",
    name: "Scalar seam mismatch",
    group: "Prepared sources",
    symbol: "Φ",
    short: "Two material preparations give the same measured scalar contrast.",
    what: "Observers perform three SWAP comparisons on matched stocks to read squared seam mismatch. A pure within-sector excitation and a uniform opposite-sector excitation both have predicted mismatch 2/3, with compatible measured intervals.",
    control:
      "The sector reader distinguishes the two preparations. The same scalar reading therefore admits two different sources.",
    reach:
      "The scalar response is the closest local probe for a radial Higgs excitation. Identifying a Higgs mode requires the same source to meet the symmetry-breaking and coupling measurements.",
    shapes: [],
    targets: ["H"],
    sources: ["particles", "survey", "scalar_boson", "scalar"],
  },
  {
    id: "octet",
    name: "Eight two-triplet colour modes",
    group: "Prepared sources",
    symbol: "8",
    short: "Two laboratories recover eight blind mode labels from joint tag counts.",
    what: "Each lab compares 16 pairs of analyzer settings on two prepared triplets after 37 native services. The reconstructed joint frequencies distinguish the eight traceless modes from the trace reference on an all-zero sector word.",
    control:
      "Dephasing a source between two coordinates ties g4 and g5. Common native real rotations preserve three antisymmetric and five symmetric traceless directions. A supplied complex phase plate distinguishes the fundamental and conjugate actions.",
    reach:
      "The finite joint-readout identity and the simultaneous fidelity bounds certify the released mode labels in the calibrated colour frame. Identifying gluons adds dynamical gauge and interaction premises.",
    shapes: ["000000000000"],
    targets: ["gluon"],
    sources: ["particles", "colour", "gauge_bosons", "assignments"],
  },
  {
    id: "face",
    name: "Antisymmetric face triple",
    group: "Prepared sources",
    symbol: "∧³",
    short: "Three tags on one face exclude equal pairs in four aligned bases.",
    what: "Both labs read the sector word and compare three tags on the same face. Across four bases they see zero equal pairs on the prepared determinant. Relative to a one-mark material reference, the one-mark face reads 0 and the two-mark face reads +1.",
    control:
      "Classical permutations, an equal-tag coherent triple and a local unread measurement fall short of the determinant witness. A two-mark reference changes the material charges. A prepared unbound triple shares the accepted face readings.",
    reach:
      "The finite witness bounds overlap with the one-dimensional antisymmetric mode and certifies tripartite entanglement on the supplied faces. A single port reads +2/3 when marked or −1/3 when clear against the one-mark reference. Bound nucleons and quark flavours require additional measurements.",
    shapes: [],
    targets: ["neutron", "proton", "u", "d", "c", "s", "t", "b"],
    sources: ["particles", "colour", "nucleons", "quarks", "matter"],
  },
  {
    id: "joint",
    name: "Matched multi-port phase",
    group: "Prepared sources",
    symbol: "Σ",
    short: "Matching trials reveals a shared phase invisible to individual ports.",
    what: "Using independent discovery and certification trials, both labs identify the participating ports and a shared three-valued phase for prepared groups of two through twelve ports after 37 services.",
    control:
      "Classical and dephased sources can match the local tags. The second joint measurement compares the sum of the Fourier-basis tags, modulo three.",
    reach:
      "The measured two-basis witness exceeds the 1/3 biseparability threshold. It certifies whole-group entanglement on the registered preparations. Group size alone leaves the Standard Model assignment open.",
    shapes: [],
    targets: [],
    sources: ["observer", "joint", "survey"],
  },
  {
    id: "route",
    name: "Routed Dirac packet",
    group: "Supplied transport",
    symbol: "ψ",
    short: "A distant detector sees arrivals on a coherent two-rail spatial route.",
    what: "An internal excitation is encoded on two rails. An accepted Interval Echo tick advances the Mamenas–Visser hand. With coherent spatial transfers supplied on a three-dimensional chart, the distant detector records a massive Dirac packet.",
    control:
      "The same receiver on the native schedule records zero distant arrivals after one tick. Both source-off banks also record zero. The routed packet admits all three charged-lepton kinematic assignments.",
    reach:
      "The field reconstruction describes a measured packet in the routed apparatus. Its conversion to physical mass, charge sign and generation needs independent calibration on that packet.",
    shapes: ["000000000000"],
    targets: ["e", "mu", "tau"],
    sources: ["flight", "field", "charged_leptons", "energy", "spacing"],
  },
  {
    id: "clock",
    name: "Clock-hand comparison",
    group: "Clock experiment",
    symbol: "τ",
    short: "An accepted discrete tick advances a separately read continuous hand.",
    what: "The listener advances a prepared Mamenas–Visser hand only on an accepted Interval Echo bit. Two detector settings read its phase. In the two-stop comparison, observers reconstruct successive rotations of both triplet hands on a shared booking history.",
    control:
      "At lower contrast the final net angles disagree as elapsed estimates on 1,080 of 1,200 two-visit histories. Reading both stops recovers two reference visits in the measured example. Some gateway alignments produce zero turn.",
    reach:
      "This is an ensemble clock for the declared bookings. A gravity interpretation requires that clocks and signal exchanges on the same regions define the proper geometry used by the theorem. Modular time also requires a specified reference population.",
    shapes: [],
    targets: [],
    sources: ["law", "times", "field"],
  },
];

export const forces = [
  {
    id: "electromagnetic",
    name: "Electromagnetism",
    symbol: "γ",
    group: "Standard Model",
    symmetry: "U(1) electromagnetic",
    mediator: "Photon",
    targets: ["photon"],
    responders: ["e", "mu", "tau", "u", "d", "c", "s", "t", "b", "W", "proton", "neutron"],
    readouts: ["polar", "boundary"],
    coupling:
      "Charged leptons, quarks, W bosons and the proton couple to an electric current. The neutral neutron also has a magnetic response. The material sector counts have their own reference and need an electric calibration.",
    what: "The source polarimeter resolves both circular launches. The distant receiver on the real native host has click probability 1/2 for either sign. The sphere experiment independently measures a response to active boundary service.",
    theorem:
      "RER’s finite Maxwell analysis bounds the continuum dispersion of its declared transverse propagator. Applying that implication here requires a measured transverse response with the same propagator, charge current and clock.",
    test: "Drive a calibrated electric current and compare polarization, transit times and receiver response at separated material circuits. Test the massless dispersion and the current coupling on the same channel.",
    sources: ["particles", "polarization", "maxwell", "intervention"],
  },
  {
    id: "strong",
    name: "Strong interaction",
    symbol: "g",
    group: "Standard Model",
    symmetry: "SU(3) colour",
    mediator: "Eight gluon components",
    targets: ["gluon"],
    responders: ["gluon", "u", "d", "c", "s", "t", "b", "neutron", "proton"],
    readouts: ["octet", "face"],
    coupling:
      "Quarks and gluons carry colour. Colour-singlet hadrons participate in strong reactions, including the residual interaction between nucleons. Singlet production, binding and scattering provide observer comparisons.",
    what: "Two observers resolve eight prepared traceless pair modes and certify a prepared antisymmetric triplet of ports. On two native level-13 face histories, a separate tomography assay bounds the overlap of the product source with that antisymmetric mode below 0.003541.",
    theorem:
      "On the calibrated pair and face, the finite readout identities turn joint counts into mode fidelities. They certify the prepared colour correlations. The exterior-register theorem assigns colour representations on its specified carrier.",
    test: "Identify common colour currents on these sources and compare order-sensitive responses in colour-singlet scattering or production. Confinement and the residual binding of nucleons need energy or scattering measurements.",
    sources: ["gauge_bosons", "nucleons", "quarks", "colour", "matter"],
  },
  {
    id: "weak",
    name: "Weak interaction",
    symbol: "W/Z",
    group: "Standard Model",
    symmetry: "Broken electroweak SU(2)ₗ × U(1)ᵧ",
    mediator: "W⁺, W⁻ and Z",
    targets: ["W", "Z"],
    responders: [
      "e",
      "mu",
      "tau",
      "nu-e",
      "nu-mu",
      "nu-tau",
      "u",
      "d",
      "c",
      "s",
      "t",
      "b",
      "proton",
      "neutron",
      "H",
    ],
    readouts: ["axes", "face"],
    coupling:
      "Weak currents link leptons and quarks, including the constituents measured through nucleon beta transitions. The Higgs couples to the massive weak bosons. Charged and neutral channels have different experimental signatures.",
    what: "An accepted turn gives opposite transitions in an internal doublet, while a sector-flip detector returns zero in both directions. Three neutral-flavour hypotheses share the local axis readouts.",
    theorem:
      "The charged- and neutral-current theorems fix raising and lowering, charge shifts, and relative neutral couplings on the specified electroweak doublets. The Mamenas–Visser tags measure an internal rotation. Identifying them with these calibrated currents is an open premise.",
    test: "Measure charged-lepton tags at charge-changing vertices and chiral neutral-current ratios on the same sources. Compare the charged and neutral spin-one resonances.",
    sources: ["particles", "charged", "neutral", "scalar"],
  },
  {
    id: "gravity",
    name: "Gravitation",
    symbol: "G",
    group: "Beyond the Standard Model",
    symmetry: "Common spacetime geometry",
    mediator: "Metric response · graviton hypothetical",
    targets: [],
    responders: [],
    readouts: ["clock", "boundary"],
    coupling:
      "The relativistic target couples to energy and momentum, including radiation. Clocks, light paths and freely moving matter provide complementary probes of one geometry.",
    what: "The two hands record duration on a shared booking history. Their rate depends on seam and material. The sphere records independently show that boundary service changes internal polarization readings.",
    theorem:
      "RER’s Einstein implication uses a common proper geometry, regional entropy and independently normalized matter stress for the same source and refinement, with controlled errors. A local measurement can close a premise when it measures that exact quantity on that construction.",
    test: "On the same material, calibrate clocks by independent signal exchange and relate a measured source to stress at the ordinary gravitational coupling. Compare predicted clock and trajectory records or close their premises by the finite implication. The listed runs supply neither a graviton detection nor that coupling.",
    sources: ["law", "times", "einstein", "formation"],
  },
];
