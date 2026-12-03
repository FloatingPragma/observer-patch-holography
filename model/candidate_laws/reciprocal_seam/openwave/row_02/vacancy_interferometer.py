"""Compare a heralded weak stock with a vacancy using two complementary port turns."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

import numpy as np

from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP, charged_write
from ..row_01.regional_moments import calibrated_turns
from .herald import quiet_return, require, single_pair_laws

HERE = Path(__file__).resolve().parent
RESULT = HERE / "vacancy-interferometer.json"
SHOTS = 32768
SEED = 202612020239


def coincidence():
    receipts = {}
    hashes = {}
    for name in ("core-bookings", "herald", "transfer-weight", "neutral-pair-threshold"):
        data = (HERE / f"{name}.json").read_bytes()
        receipts[name] = json.loads(data)
        hashes[name] = sha256(data).hexdigest()
    core, herald = receipts["core-bookings"], receipts["herald"]
    transfer, threshold = receipts["transfer-weight"], receipts["neutral-pair-threshold"]
    for key in ("core-bookings", "herald", "transfer-weight"):
        require(threshold["inputs_sha256"][key+".json"] == hashes[key], "Input receipt changed")
    birth = core["selected_pairs"][0]
    require(birth == herald["selected_births_and_quiet_contacts"][0] and
            birth["endpoints"] == [transfer["candidate"], transfer["partner"]], "Birth mismatch")
    require(core["input_sha256"] == transfer["input_sha256"], "Material hashes differ")
    vacancy = transfer["vacant_receiver"]
    eligible = [e for e in birth["later_contacts_by_endpoint"][0]
                if e["peer_offset"] == vacancy and e["peer_load"] == 0 and e["decision"] == "quiet"]
    require(len(eligible) == 1 and vacancy in transfer["eligible_vacant_receivers_in_contact_order"],
            "The release lacks the recorded enrolled vacancy")
    order = [DOUBLE if load == 2 else VACANT for load in birth["formation_loads"]]
    law = single_pair_laws(order)["formed"]
    require(law[0,1] == law[1,0] == Fraction(1,2), "Original herald mismatch")
    mark_given_tag = {tag:{} for tag in ("charged","neutral")}
    for (coin, contrast, stock, other), amplitude in charged_write(*order).items():
        require({stock,other} == {WEAK_UP,WEAK_DOWN}, "Birth read outside the weak pair")
        tag = "charged" if other == WEAK_UP else "neutral"
        mark_given_tag[tag][f"coin {coin}, contrast {contrast}"] = str(2*abs(amplitude)**2)
    require(mark_given_tag["charged"] == mark_given_tag["neutral"], "Formation collar selects the tag")
    require(quiet_return() == 47, "Coarse quiet restoration changed")
    energies = [Fraction(m["charged_endpoint"]) for m in threshold["work_completions_in_apparatus_gaps"]]
    return hashes, transfer["candidate"], transfer["partner"], vacancy, eligible[0]["rank"], energies, mark_given_tag


def fringe(rail_a, rail_b, component, marked=False):
    """Trace out the weak code and any which-path pointer, then recombine and read."""
    spin = np.eye(2, dtype=complex)[:, component]
    marker_a = np.array([1,0])
    marker_b = np.array([0,1]) if marked else marker_a
    split = np.stack([np.kron(marker_a, rail_a @ spin), np.kron(marker_b, rail_b @ spin)])/sqrt(2)
    path_record = split @ split.conj().T
    analyzers = np.array([[1, 1], [1, -1j]], dtype=complex)/sqrt(2)
    probabilities = [np.vdot(vector, path_record @ vector).real for vector in analyzers]
    return np.clip(probabilities, 0, 1)


def run():
    hashes, candidate, herald, vacancy, rank, energies, mark_given_tag = coincidence()
    _, frame = oriented_cell_frames()
    antipodes = [next(j for j in range(12) if frame[:, j] == -frame[:, p]) for p in range(12)]
    commands, _, charges = calibrated_turns()
    require(charges[4:6] == [0, -3], "Changed neutral and charged tag")
    words = {}
    for port, opposite in enumerate(antipodes):
        for idx, sign in enumerate((1,-1)):
            word = commands[2*opposite+idx] @ commands[2*port+idx]
            require(np.allclose(word, np.exp(-1j*sign*pi/6)*np.eye(2), atol=1e-13, rtol=0),
                    "An antipodal measured word is spin dependent")
            words[port, sign] = word
    identity = np.eye(2, dtype=complex)
    specification = [
        ("quiet", (), (), False),
        ("positive_A", ((0, 1),), (), False),
        ("negative_A", ((0, -1),), (), False),
        ("positive_B", (), ((0, 1),), False),
        ("positive_both", ((0, 1),), ((0, 1),), False),
        ("dephased_paths", ((0, 1),), (), True),
        ("held_two_positive_A", ((3, 1), (5, 1)), (), False),
        ("held_two_negative_A", ((3, -1), (5, -1)), (), False),
    ]
    rng = np.random.default_rng(SEED)
    radius = sqrt(log(2*len(specification)*2*2/0.01)/(2*SHOTS))
    panels = []
    conditional_counts = {}
    for name, steps_a, steps_b, mark_path in specification:
        rails = []
        for steps in (steps_a, steps_b):
            result = identity.copy()
            for step in steps:
                result = words[step] @ result
            rails.append(result)
        tags = {}
        for component, tag in enumerate(("neutral","charged")):
            probabilities = fringe(*rails, component, marked=mark_path)
            counts = rng.binomial(SHOTS, probabilities)
            require(np.all(abs(counts/SHOTS-probabilities) < radius), "Count enclosure missed")
            conditional_counts[name,tag] = counts
            tags[tag] = {"predicted_XY":probabilities.round(8).tolist(), "plus_counts_XY":counts.tolist()}
        panels.append({"setting":name, "port_word_A":steps_a, "port_word_B":steps_b, "readings":tags})

    blind = []
    # Predict the two reserved ports from the single-word reads made on port 0.
    # On the simultaneous count enclosure, |z_hat-z| <= 2 sqrt(2) radius.
    zerr = 2*sqrt(2)*radius
    comparison_radius = radius + (2*zerr+zerr**2)/2
    for sign in ("positive","negative"):
        for tag in ("neutral","charged"):
            single = 2*conditional_counts[sign+"_A",tag]/SHOTS-1
            word_prediction = complex(*single)**2
            predicted = (1+np.array([word_prediction.real, word_prediction.imag]))/2
            measured = conditional_counts["held_two_"+sign+"_A",tag]/SHOTS
            require(max(abs(predicted-measured)) <= comparison_radius, "Held-out fringe missed")
            blind.append({"sign":sign, "tag":tag, "predicted_XY":predicted.round(8).tolist(),
                          "measured_XY":measured.round(8).tolist()})

    # Conditional power calculation. For a massive free excitation, propagation
    # adds exp(-i E0 tau/hbar) along each arm if the proper-time action is established.
    sensitivity = []
    for difference in (0, pi/4):
        predicted = []
        for energy in energies:
            phase = np.exp(-1j*float(energy)*difference)
            predicted.append(fringe(phase*identity, identity, 1).round(8).tolist())
        sensitivity.append({"gap_times_proper_time_difference_over_hbar":difference,
                            "predicted_XY_if_free_proper_time_action_holds":predicted})
    require(sensitivity[0]["predicted_XY_if_free_proper_time_action_holds"][0] ==
            sensitivity[0]["predicted_XY_if_free_proper_time_action_holds"][1], "Equal-time offset visible")
    return {"law":"Reciprocal Seam v3", "seed":SEED, "receipt_sha256":hashes,
            "candidate_herald_vacancy_offsets":[candidate,herald,vacancy], "original_contact_rank":rank,
            "native_formation_collar_conditioned_on_partner_reading":mark_given_tag,
            "scope":"The primary birth/contact and vacancy at release come from the Level 202 receipts. The coherent half-swap of the vacancy and stock, port words at release, path marking and paired fringe meters are added instruments on separately prepared replicas. No additional material history is inferred.",
            "port_antipodes_zero_based":antipodes, "signed_scalar_words_verified":len(words),
            "preparations_per_tag_setting_quadrature":SHOTS, "joint_99pct_probability_halfwidth":radius,
            "panels":panels, "held_out":blind, "held_out_joint_99pct_comparison_halfwidth":comparison_radius,
            "candidate_rest_energy_completions_in_apparatus_gaps":list(map(str,energies)),
            "proper_time_design_predictions_only":sensitivity}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(), indent=2)+"\n"
    if args.verify:
        require(json.loads(output) == json.loads(RESULT.read_text()), "Stored result differs")
    else:
        RESULT.write_text(output)
    print(f"Verified {RESULT.name}" if args.verify else f"Wrote {RESULT.name}")
