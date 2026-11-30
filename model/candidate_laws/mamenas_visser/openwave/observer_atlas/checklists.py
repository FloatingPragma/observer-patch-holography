"""Observable outcomes to record for each prioritized atlas experiment."""

from dataclasses import dataclass


@dataclass(frozen=True)
class Followup:
    key: str
    title: str
    outcome: str
    after: tuple[str, ...]
    evidence: str
    rows: tuple[int, ...]
    effort: int = 2


SMART_OUTCOMES = {
    "colour-records": "Read a centre-sensitive endpoint contrast, fractional impulse and singlet fusion on the same transported stocks. Decide whether the colour assignment survives matched spectra and changed-twist controls.",
    "charged-records": "Compare signed charge, spatial rotation and exchange on freely formed donors. Use independent momentum and clock–energy records at held kicks to test whether the same source meets the finite mass-shell premises.",
    "field-records": "Compare moving clocks and directional receiver records on the independently ranged construction. Verify transfer of the rod and clock across held source and motion settings.",
    "gravity-records": "Measure proper volume, pressure, area and exterior clock or flight records on matched ordinary material. Determine whether independently calibrated ordinary stress enters the finite geometry implication on that construction.",
    "decay-records": "On the same retained events, record parent and daughter tags, neutral energy and the signed charge census. Compare the source-off and changed-current controls and keep every refusal.",
}


SMART_FOLLOWUPS = (
    Followup("confinement-work", "Close the colour-force comparison · OW-12, OW-22",
             "Vary pin separation for the identified colour pair. Compare held static work and screening, with independently measured distance and energy units, against the binary-parity control.",
             ("colour-records",), "#assessment-ow-22", (12, 22)),
    Followup("electron-observables", "Test electron charge, clock, spin and magnetic response · OW-01–07",
             "On identified charged donors, compare charge splits, recoil and clock lines, the signed rotation and exchange witnesses, and magnetic work for held field orientations. Reuse the scoped persistence theorem and verify its preparation on the enrolled donors.",
             ("charged-records",), "/sources/electron_openwave", (1, 2, 3, 4, 5, 6, 7), effort=3),
    Followup("hadron-bindings", "Bind and weigh identified hadrons and nuclei · OW-13–18",
             "Measure breakup and formation work on identified singlets. Compare held proton and neutron masses and charge profiles, deuteron binding and quadrupole, isotope levels and halo signatures, and pion/kaon thresholds and decay records.",
             ("colour-records",), "#branch-2", (13, 14, 15, 16, 17, 18), effort=3),
    Followup("field-benchmarks", "Test electric and transverse field predictions · OW-20, OW-21, OW-23, OW-29",
             "Compare held Coulomb work, inertial-frame records and transverse phase on the same ranged apparatus. Vary physical momentum at fixed aperture to separate running from detector geometry.",
             ("field-records",), "#branch-3", (20, 21, 23, 29), effort=3),
    Followup("wave-and-orbitals", "Test matter dispersion and native bound levels · OW-30, OW-31",
             "Compare held matter arrivals and phases at multiple momenta. On the law-generated radial interaction, compare transition frequencies and their selection rules with the scoped hydrogen-like result.",
             ("field-records", "charged-records"), "#assessment-ow-30", (30, 31), effort=3),
    Followup("muon-decay", "Identify muon decay on retained events · OW-08, OW-09, OW-24",
             "Match the identified charged daughter and neutral products to the same muon-tagged event. Record charge, energy and waiting-time distributions. Apply the annihilation and lightness implications where their measured preparations coincide.",
             ("decay-records",), "#branch-1", (8, 9, 24)),
    Followup("beta-decay", "Record neutron beta decay · OW-25",
             "On identified neutron stock, compare same-event proton, electron and neutral-product counts and signed currents against mirrored and source-off arms.",
             ("decay-records", "hadron-bindings"), "#assessment-ow-25", (25,)),
    Followup("lepton-spectrum", "Weigh three independently identified charged leptons · OW-11",
             "Measure held recoil and standing lines on all three identified roles with a common reader. Compare both dimensionless mass ratios with all three target masses withheld from fitting.",
             ("charged-records",), "/planning/showy#lepton-shells", (11,), effort=3),
    Followup("neutrino-mixing", "Resolve neutral flavour at held baselines · OW-09, OW-10",
             "Identify production and detection flavour tags on the measured light neutral family. Compare the held distance and energy dependence of the transition counts with the blank and changed-current controls.",
             ("decay-records",), "#assessment-ow-10", (9, 10)),
    Followup("ordinary-gravity", "Test ordinary gravity and metric records · OW-26, OW-27",
             "Apply the finite stress-to-geometry implication with the ordinary coupling fixed. Compare its held predictions for independently launched probes, exterior clocks and directions, with source-alone controls.",
             ("gravity-records",), "#branch-4", (26, 27)),
    Followup("overlap-source", "Test the excess gravity source · OW-19",
             "On the same proper balls, independently measure the overlap contribution including its pressure and compare its inferred effect at the ordinary coupling. Propagate the source and geometry errors through the finite implication.",
             ("gravity-records",), "#assessment-ow-19", (19,)),
    Followup("expansion-history", "Test expansion or horizon selection · OW-28",
             "Freeze the native rule and compare clock, distance and redshift records across held directions and epochs. Record whether one law supplies the selected horizon and the expansion history.",
             ("gravity-records",), "#assessment-ow-28", (28,), effort=3),
)


SHOWY_OUTCOMES = {
    "charged-species": "Measure a native neutral product spectrum below a candidate charged drop on their common clock. Join both individual neutral product reads and a compensating current to the same charged daughter, with an independent work check. Test all six family assignments with masses held out.",
    "native-four-momentum": "Compare reciprocal longitudinal impulse and the free energy increment with independently calibrated physical rods and clocks on the same marked band. Test the finite shell at smaller windings and carry the refinement error into the physical implication.",
    "lepton-shells": "Weigh all three tagged sources with the common meter. Compare independently measured recoils at held momenta with the resting lines and record whether each source meets the finite mass-shell hypotheses.",
    "lepton-masses": "Record all three internally measured rest masses, both independent ratios and their joint uncertainties, with the target masses held out. For a MeV/c² result, show the transfer from an independent physical standard.",
    "neutral-tags": "Join the measured zero-current and lightness records to independent charged production and detection tags on the retained neutral family. Keep the count of unmatched events.",
    "colour-tags": "Compare the same one-port spectra at different joint colour correlations, then test fractional impulse and held flavour tags on the admitted transported stocks.",
    "boson-tags": "On native launches compare transverse polarization, both charged weak-current signs, the neutral-current response and the scalar coupling. Use a changed-apparatus control to decide which mode can be identified.",
    "neutral-flights": "Compare held distance and energy bins under the matched flavour dictionary. Record the independently inferred oscillation phases and their uncertainties with the blank and changed-current controls.",
    "hadron-thresholds": "Record independent production thresholds and binding work on identified bound states. Freeze the quark mass scheme and scale before testing held scattering or decay records.",
    "boson-resonances": "Measure near-zero-momentum dispersion for the photon and colour field, and rest thresholds or recoil for both W signs, Z and the scalar on identified native modes.",
    "neutrino-spectrum": "Compare a held recoil or threshold measurement to the inferred splittings. Record constraints on the absolute scale and distinguish each mass estimate from its bound.",
    "quark-spectrum": "Publish six flavour masses in the frozen scheme and scale with held proton and neutron masses. Record whether an independent confinement-sensitive comparison agrees.",
    "boson-spectrum": "Record massless limits for the photon and all eight colour channels, masses for both W signs and Z, and a Higgs resonance mass tied to its independently identified couplings.",
}


SHOWY_ORDER = (
    "charged-species", "native-four-momentum", "lepton-shells", "lepton-masses",
    "neutral-tags", "colour-tags", "boson-tags",
    "neutral-flights", "hadron-thresholds", "boson-resonances",
    "neutrino-spectrum", "quark-spectrum", "boson-spectrum",
)
