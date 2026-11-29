"""Qualitative species assignments on the measured preparations and their nearest alternatives."""


def comparison(key):
    if key in ("u", "c", "t", "d", "s", "b"):
        up = key in ("u", "c", "t")
        mark = "1 (+2/3 material units)" if up else "0 (−1/3 material units)"
        lead = f"A three-mode constituent on the antisymmetric face with sector bit {mark} against the one-mark reference."
        rival = "Each family shares the same constituent record. Another face gives both fractional means by changing only the reference."
        ties = ["u", "c", "t"] if up else ["d", "s", "b"]
        partner = ("A 0 tag is −2/3 against the two-mark reference." if up else
                   "A 1 tag is +1/3 against the two-mark reference.")
        partner += " Switching material references supplies the sign convention. An independent conjugate colour and electric response is open."
    elif key in ("e", "mu", "tau"):
        lead = "The two-rail internal excitation with a massive Dirac dispersion on the supplied coherent spatial route."
        rival = "The three single-seam phase levels fail the charged-lepton mass-gap ratio even when both triplets are available."
        ties = ["e", "mu", "tau"]
        partner = "The routed packet has no electric sign calibration to select its antilepton branch."
    elif key in ("nu-e", "nu-mu", "nu-tau"):
        lead = "Three locally mixing axis tags within a sharp sector, with a conjugate preparation for the weak-channel comparison."
        rival = "Ordinary rotation of one internal triplet gives the measured tag changes. No charged-lepton flavour or flight baseline selects an axis."
        ties = ["nu-e", "nu-mu", "nu-tau"]
        partner = "Reversing a circular polarization does not tag the conjugate weak interaction. The charged daughter would distinguish that channel."
    else:
        lead, rival = {
            "photon": ("The two signed circular polarizations inside one retained triplet.",
                       "A stationary polarized register has the same records. The distant receiver is blind to their sign on the tested real host."),
            "gluon": ("Eight distinguishable traceless modes jointly encoded on two triplets in a calibrated colour frame.",
                      "Independently prepared colour correlations explain the records. Common native rotations preserve a three-plus-five split."),
            "W": ("Opposite transitions between two calibrated internal tags in the same sector on an accepted tick.",
                  "A single real rotation drives both directions. The sector-changing alternative has zero events in both directions. Independent charged currents and a propagating vector pole are unresolved."),
            "Z": ("A polarization within one sector as a neutral-vector probe, with the RER broken neutral current as the field target.",
                  "An ordinary local rotation accounts for the signal without a neutral-current resonance."),
            "H": ("A disturbance of measured seam contrast as a scalar source, with the radial doublet response as the RER field target.",
                  "A pure within-sector excitation and an opposite-sector uniform excitation can have identical scalar readings."),
        }[key]
        ties = []
        partner = {"W": "With x designated the lower tag, x to y raises and y to x lowers the tag. The signs refer to the internal analyzer.",
                   "gluon": "The eight components use one calibrated colour basis. Charge conjugation acts within the octet.",
                   "photon": "The two circular signs are polarizations of the same photon hypothesis.",
                   "Z": "The neutral-current target is self-conjugate.",
                   "H": "The neutral radial-mode target is self-conjugate."}[key]
    return {"closest_tested_candidate": lead, "nearest_alternative_or_exclusion": rival,
            "conjugate_or_signed_reading": partner,
            "species_tied_on_this_measurement": [other for other in ties if other != key]}


def nucleons():
    result = []
    for name, word, charge, content, alternative, missing in (
        ("neutron", "100", "0", "udd", "neutral", "neutral electric response, spin one half and proton, electron and electron-antineutrino beta-decay records"),
        ("proton", "110", "+1", "uud", "positive", "positive electric flux, spin one half and a reproducible stable bound mass against separated constituents"),
    ):
        result.append({
            "id": name, "name": name.capitalize(), "family": "Composite nucleons", "particle": name.capitalize(),
            "partner": f"anti{name}", "SM_charge_in_e": charge, "SM_spin": "1/2", "SM_valence_content": content,
            "status": "open",
            "closest_tested_candidate": f"Three antisymmetrically correlated triplets on a face with sector word {word}.",
            "measured_material_charge": int(charge),
            "nearest_alternative_or_exclusion": f"A prepared {alternative} determinant has the same record without any binding. Spin-three-halves baryons with the same valence content also share these tested labels.",
            "field_or_detector_needed": f"Measure {missing} on the same material. Calibrate the external material reference against an electric current.",
            "conjugate_candidate": {"sector_word_up_to_relabelling": word.translate(str.maketrans("01", "10")),
                                    "reference_marks": 2, "relative_material_charge": -int(charge)},
            "conjugate_record": "The same face records admit the bit-complement labels against a two-mark reference. Complex conjugation fixes the determinant density. A baryon-sensitive interaction would distinguish matter from antimatter.",
        })
    return result
