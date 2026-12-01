"""Observable outcomes to record for each prioritized atlas experiment."""

from dataclasses import dataclass

from .roadmaps import MV_EVIDENCE, Task


@dataclass(frozen=True)
class Followup:
    key: str
    title: str
    outcome: str
    after: tuple[str, ...]
    evidence: str
    rows: tuple[int, ...]


SMART_CLOSURE = (
    Task(
        "ow09-independent-enrollment",
        "Enroll OW-09 sources by the recorded formation bookings",
        f"{MV_EVIDENCE}/row_09/formation_enrollment/README.md#enroll-every-archived-booking",
        row=9,
        outcome=(
            "The census uses the pre-existing eight-sign setting on all 1,000 level-202 center dates. "
            "Both sectors and all three boards are included. The 154 zero settings and every other "
            "original sign word remain in the records."
        ),
        completed=True,
    ),
    Task(
        "ow09-all-product-records",
        "Join charge and flight on the enrolled OW-09 releases",
        f"{MV_EVIDENCE}/row_09/formation_enrollment/README.md#join-charge-and-flight",
        ("ow09-independent-enrollment",),
        row=9,
        outcome=(
            "Booked cooling, collection and zero excess current join the flight reading on the same retained "
            "product. Sector 1 gives inertia ratios from 0.1197292 to 0.2923065 over all 192 comparisons. "
            "All 192 sector 0 comparisons give lower bounds of at least 0.3272046. The result uses the stated guide."
        ),
        completed=True,
    ),
    Task(
        "ow02-complete-rest-work",
        "Measure the complete OW-02 work across empty, single and paired loads",
        "/sources/local_rest_work",
        row=2,
        outcome=(
            "First qualify a complete work ledger or prove that its terms have separate support. Enroll "
            "freely formed localized sources before weighing them and fix the 511 keV single-source anchor. "
            "Test both removal orders and an injected pair cost. If the work meter resolves that control, "
            "test the held 1,022 keV pair reading with apparatus work included."
        ),
    ),
)


SMART_OUTCOMES = {
    "colour-records": "Freeze a conjugate-pair preparation and a centre-sensitive reader that distinguishes the arriving stock from a routing blank. Read the unfiltered pair witness and fractional signed response on the transported stock. Compare complete interaction work on the held pair at two physical distances. Use the sharp transition references, separate work meters and matched routing phase as independent controls. Use the untouched bypass and the two-copy zero-debit code. Keep the tested real contact, the transported clear-sector phase and the sector-overlap restriction. Keep the native retained orientation transfer. Keep the separate clear and marked bridge work clocks. Keep the measured source-matched neutral reference. Compare each calibrated marked history under ordered and reversed loops, with both source-blind cubic references. Read all other work words while testing the shared phase against the cubic target.",
    "charged-records": "Enroll a freely formed carrier through a source-linked charge or daughter tag that persists on held bookings. Check it with a clear receiver and a marked-peer control. On that same arrival, measure signed physical charge, momentum and free-energy increment with apparatus work recorded. Use the spin and exchange tests on the enrolled carrier.",
    "field-records": "Check that the independently ranged rod and clock transfer to held motion settings. At an optical receiver compare source energy loss, receiver absorption and independently measured work on the same emission. Use the near common marked clock, the cold mismatch control and the shifted retained paths. Independently identify the phase of the partial record. Keep the implemented exchange material specimen and both local quadratures. Use the two locally addressed tags and both material phase reports. Test the same four-report current implication on a native retained reciprocal path before comparison commitment. A source-linked absorbed mode qualifies for the transverse dispersion test.",
    "gravity-records": "On the same proper ball, combine complete controller and material work with independently measured strain, volume and area. Use the independently ranged dilation as a pressure control and the compensated fixture to detect directional work at fixed volume. Keep the paired-copy write and reset ledger and the same-count cross-gap control. Use the complete stationary enrolled rotor means to test the material sink. Identify an independently measured reservoir and join the actual refresh work to proper strain on that same preparation. Test whether that ordinary stress meets the finite stress-to-geometry premises at the ordinary coupling. Carry the errors to the predicted exterior clock or flight comparison.",
    "decay-records": "Attach the calibrated signed crossing and heat readers to a source-native daughter. Compare parent loss, daughter gain, individual neutral-product readings and apparatus work on the same event. Keep the transported selector and signed X control. Keep the one-turn and two-sweep gap exclusions and the independent time-stretch control. Check the archived local tick counts and the fixed-conversion limit before qualifying both clock ratios and the date trigger on the physical two-product source. Read individual output occupations before combining their heat. Include all refusals.",
}


SMART_FOLLOWUPS = (
    Followup("priority-2-native-even-work", "Measure a phase-even response and independent work on a fixed native flight word",
             "Screen a new native flight word for preserved winding and a stable moving-minus-standing clock increment at one and two periods. If both checks pass, read opposite signs at two held magnitudes and meter the energy, preparation and switching work on the same releases. The tested five- and seven-port returns change winding and clock rate.",
             (), "/sources/held_native_recoil", (2,)),
    Followup("confinement-work", "Close the colour-force comparison · OW-12, OW-22",
             "Vary pin separation for the identified colour pair. Compare held static work and screening, with independently measured distance and energy units, against the binary-parity control.",
             ("colour-records",), "#assessment-ow-22", (12, 22)),
    Followup("electron-observables", "Test electron charge, clock, spin and magnetic response · OW-01–07",
             "On identified charged donors, compare charge splits, recoil and clock lines, the signed rotation and exchange witnesses, and magnetic work for held field orientations. Reuse the scoped persistence theorem and verify its preparation on the enrolled donors.",
             ("charged-records",), "/sources/electron_openwave", (1, 2, 3, 4, 5, 6, 7)),
    Followup("hadron-bindings", "Bind and weigh identified hadrons and nuclei · OW-13–18",
             "Measure breakup and formation work on identified singlets. Compare held proton and neutron masses and charge profiles, deuteron binding and quadrupole, isotope levels and halo signatures, and pion/kaon thresholds and decay records.",
             ("colour-records",), "#branch-2", (13, 14, 15, 16, 17, 18)),
    Followup("field-benchmarks", "Test electric and transverse field predictions · OW-20, OW-21, OW-23, OW-29",
             "Compare held Coulomb work and inertial-frame records on the ranged apparatus. For an energy-linked optical emission, measure frequency against independently read momentum near zero, with two transverse polarizations and fixed aperture. Test the gap and slopes across held momenta.",
             ("field-records",), "#branch-3", (20, 21, 23, 29)),
    Followup("wave-and-orbitals", "Test matter dispersion and native bound levels · OW-30, OW-31",
             "Compare held matter arrivals and phases at multiple momenta. On the law-generated radial interaction, compare transition frequencies and their selection rules with the scoped hydrogen-like result.",
             ("field-records", "charged-records"), "#assessment-ow-30", (30, 31)),
    Followup("muon-decay", "Identify muon decay on retained events · OW-08, OW-09, OW-24",
             "Match the identified charged daughter and neutral products to the same muon-tagged event. Record charge, energy and waiting-time distributions. Apply the annihilation and lightness implications where their measured preparations coincide.",
             ("decay-records",), "#branch-1", (8, 9, 24)),
    Followup("beta-decay", "Record neutron beta decay · OW-25",
             "On identified neutron stock, compare same-event proton, electron and neutral-product counts and signed currents against mirrored and source-off arms.",
             ("decay-records", "hadron-bindings"), "#assessment-ow-25", (25,)),
    Followup("lepton-spectrum", "Weigh three independently identified charged leptons · OW-11",
             "Weigh the three independently identified charged carriers with the same recoil and rest-line readers. Keep all three target masses out of fitting and propagate joint calibration uncertainty into both ratios. The fixed X/Y/Z orbital ranking fails the required identity check.",
             ("charged-records",), "/planning/showy#lepton-shells", (11,)),
    Followup("neutrino-mixing", "Resolve neutral flavour at held baselines · OW-09, OW-10",
             "Enroll parents by an independent clock and identify production and detection flavour tags on the same released neutral stock. Compare the held distance and energy dependence of the transition counts with the blank and changed-current controls.",
             ("decay-records",), "#assessment-ow-10", (9, 10)),
    Followup("ordinary-gravity", "Test ordinary gravity and metric records · OW-26, OW-27",
             "Apply the finite stress-to-geometry implication with the ordinary coupling fixed. Compare its held predictions for independently launched probes, exterior clocks and directions, with source-alone controls.",
             ("gravity-records",), "#branch-4", (26, 27)),
    Followup("overlap-source", "Test the excess gravity source · OW-19",
             "On the same proper balls, independently measure the overlap contribution including its pressure and compare its inferred effect at the ordinary coupling. Propagate the source and geometry errors through the finite implication.",
             ("gravity-records",), "#assessment-ow-19", (19,)),
    Followup("expansion-history", "Identify the center observer's causal horizon · OW-28",
             "Track three tagged generators of an ingoing null front from the level-202 screen. Independently range the same angular pencil at two cuts, bound their proper time separation and test the reader with a nonzero-drift control. Propagate the measured area error into the vacuum rate.",
             ("gravity-records",), "/sources/horizon_radial_readout", (28,)),
)


SHOWY_OUTCOMES = {
    "photon-absorption": "Enroll a collective mode with a measured electric-current coupling and a colour-singlet response. Join source debit and receiver credit with the signed arrival phase on the same read. Keep the native word-only and supplied coherent collector controls.",
    "electron-release": "On one charged arrival, use a complete carrier with a registered spatial action. Compare the full turn and perpendicular commutator against independent spinor and scalar-phase controls. If the spinor signs agree, compare displacement and the complete work record on that same carrier.",
    "photon-dispersion": "Join both transverse responses on the same common clock with independently calibrated spatial momentum. Check the native field generator of that mode and its frequency against the finite carrier symbol. Use the supplied three-copy receiver to verify sensitivity.",
    "charged-species": "Freeze a charged-family discriminator from signed currents or downhill decays on the enrolled free sources. For each decay, join the charged daughter, both neutral product energies and apparatus work on a common clock. Test the six assignments with lepton masses held out. Report which names the readings distinguish.",
    "native-four-momentum": "Calibrate physical momentum independently of the phase analyzer and orbital work ruler. Join native motion work on the same free arrival with the full field energy and store debit. Compare the remaining increment across independently calibrated rulers and test the finite mass shell.",
    "lepton-shells": "Weigh all three tagged sources with the common meter. Compare independently measured recoils at held momenta with the resting lines and record whether each source meets the finite mass-shell hypotheses.",
    "lepton-masses": "Record all three internally measured rest masses, both independent ratios and their joint uncertainties, with the target masses held out. For a MeV/c² result, show the transfer from an independent physical standard.",
    "neutral-tags": "Find a native repeated comparison that transports the joint label beyond the first separate turn. Compare its selective current on matched charge arrivals under independently changed spectators. Keep both signs and all refusals with masses held out.",
    "colour-tags": "Measure an independently transported common centre action in the paired record. Compare the signed conjugate phase across the full code with winding-matched and equal-acceptance relative-turn controls.",
    "boson-tags": "Test a native source for the field correction. Compare both commands on both sharp inputs with matched timed fields, X and scalar records and separately retained work readings. Use the bounded-time supplied face correction as the control.",
    "neutral-flights": "Compare held distance and energy bins under the matched flavour dictionary. Record the independently inferred oscillation phases and their uncertainties with the blank and changed-current controls.",
    "hadron-thresholds": "Record independent production thresholds and binding work on identified bound states. Freeze the quark mass scheme and scale before testing held scattering or decay records.",
    "boson-resonances": "Measure a spin-one threshold or recoil on each signed weak vertex and on the neutral vector response. Test a scalar pole on the source with the measured matter or vector coupling. Use held clock windows for each candidate.",
    "neutrino-spectrum": "Compare a held recoil or threshold measurement to the inferred splittings. Record constraints on the absolute scale and distinguish each mass estimate from its bound.",
    "quark-spectrum": "Publish six flavour masses in the frozen scheme and scale with held proton and neutron masses. Record whether an independent confinement-sensitive comparison agrees.",
    "boson-spectrum": "Record massless limits for the photon and all eight colour channels, masses for both W signs and Z, and a Higgs resonance mass tied to its independently identified couplings.",
}


SHOWY_ORDER = (
    "photon-absorption", "electron-release",
    "photon-dispersion", "charged-species", "native-four-momentum", "lepton-shells", "lepton-masses",
    "neutral-tags", "colour-tags", "boson-tags",
    "neutral-flights", "hadron-thresholds", "boson-resonances",
    "neutrino-spectrum", "quark-spectrum", "boson-spectrum",
)
