"""Compare transported charged-clock tags on the next actual held service."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..charged_partner_retrodiction.__main__ import REPORT as SOURCE
from ..neutral_current import archive, booked_words, law, reciprocal, recorded_owners, sim
from ..neutral_partner_return import axes
from ..partner_clock_tags.__main__ import offered_partner
from ..retained_host_rejection.__main__ import enroll


REPORT = Path(__file__).with_name("receipt.json")
BANK_SEEDS = (984167, 984179)
SHOTS = 2**19
TOL = 2e-12
MARGIN = log(2*256/.01)


def held_services(peer, destination):
    """Every incident appointment in its original local order."""
    output, beginning = [], {}
    for date, row in enumerate(booked_words(peer)):
        order = range(30) if date % 2 == 0 else range(29, -1, -1)
        beginning[date] = len(output)
        for seam in order:
            edge = law.LABELLING[seam]
            if destination in edge:
                output.append((date, seam, edge, int(row[seam])))
        for slot, (port, edge) in enumerate(peer["gateways"]):
            if port == destination:
                output.append((date, 30 + slot, edge, int(row[30 + slot])))
    return output, beginning


def marked_turn(appointment):
    _, _, edge, byte = appointment
    full = sim.rotation(*edge, byte.bit_count())
    np.testing.assert_allclose(full[:3, 3:], 0, atol=TOL, rtol=0)
    np.testing.assert_allclose(full[3:, :3], 0, atol=TOL, rtol=0)
    return full[3:, 3:]


def clock_axes(turn):
    circular, phases, axial = axes(turn)
    return np.column_stack((axial, circular)), phases[0]


def frames(peer, destination, dates):
    appointments, beginning = held_services(peer, destination)
    transitions, witness = [], None
    for date in dates:
        initial, holding = appointments[beginning[date]:beginning[date] + 2]
        assert initial[0] == date and initial[1] < 30
        axes_before, gap_a = clock_axes(sim.rotation(*initial[2], sim.SHOTS)[3:, 3:])
        first, next_turn = marked_turn(initial), marked_turn(holding)
        local_frame = first @ axes_before
        later_frame = next_turn @ local_frame
        np.testing.assert_allclose(later_frame.conj().T @ next_turn @ local_frame,
                                   np.eye(3), atol=TOL, rtol=0)
        transition = abs(later_frame.conj().T @ local_frame)**2
        np.testing.assert_allclose(transition.sum(axis=1), 1, atol=TOL, rtol=0)
        transitions.append(transition)
        if not np.allclose(next_turn, np.eye(3), atol=TOL, rtol=0):
            basis_b, gap_b = clock_axes(next_turn)
            overlap = abs(local_frame.T.conj() @ basis_b)**2
            candidate = (float(overlap.min()), initial, holding, [gap_a, gap_b], overlap)
            if witness is None or candidate[0] > witness[0]:
                witness = candidate
    return np.asarray(transitions), witness


def draw(rng, probabilities):
    weights = np.rint(probabilities*10**13).astype(np.int64)
    if weights.ndim == 1:
        weights = weights[None, :]
    row = np.arange(len(weights))
    weights[row, weights.argmax(axis=1)] += 10**13 - weights.sum(axis=1)
    sampling = weights/10**13
    np.testing.assert_allclose(sampling, np.atleast_2d(probabilities), atol=TOL, rtol=0)
    return rng.multinomial(SHOTS, sampling)


def compare(transitions, populations, witness, labs):
    offered = len(transitions)*SHOTS
    for row in populations:
        np.testing.assert_allclose(row.sum(), 1, atol=TOL, rtol=0)
    panels = []
    _, initial, following, gaps, overlap = witness
    for rng in labs:
        signed = np.stack((np.cos(gaps), np.sin(gaps)), axis=1)
        ramsey = rng.binomial(SHOTS, (1 + signed)/2)
        quadratures = 2*ramsey/SHOTS - 1
        measured = np.arctan2(quadratures[:, 1], quadratures[:, 0])
        gap_radius = np.arcsin(2*sqrt(MARGIN/SHOTS))
        np.testing.assert_allclose(measured, gaps, atol=gap_radius, rtol=0)
        assert measured.min() > gap_radius and measured.max() + gap_radius < np.pi
        calibration = draw(rng, overlap)
        radius = sqrt(MARGIN/(2*SHOTS)) + TOL
        assert (calibration/SHOTS - radius).min() > 0
        picks = []
        for transition in (transitions, np.broadcast_to(np.eye(3), transitions.shape)):
            accepted = np.einsum("ti,tij->tij", populations, transition)/2
            full = np.column_stack((accepted.reshape(-1, 9), np.full(len(accepted), .5)))
            counts = draw(rng, full)
            joint = counts[:, :9].sum(axis=0).reshape(3, 3)
            arrivals = int(joint.sum())
            wrong = float((arrivals - np.trace(joint))/arrivals)
            eps = sqrt(MARGIN/(2*offered)) + TOL
            rate = arrivals/offered
            prediction = 1 - np.trace(accepted.sum(axis=0))/accepted.sum()
            radius_conditional = (1 + wrong)*eps/(rate-eps)
            assert abs(rate - .5) <= eps
            assert abs(wrong-prediction) <= radius_conditional
            picks.append({"charged_line_transitions": joint.tolist(), "other_charge_order": offered-arrivals,
                          "held_mismatch_interval": np.round([max(0, wrong-radius_conditional),
                                                              wrong+radius_conditional], 12).tolist(),
                          "tag_words_sha256": sha256(counts.astype("<i8").tobytes()).hexdigest()})
        panels.append({"ramsey_bright_clicks": ramsey.tolist(), "measured_gaps_rad": np.round(measured, 12).tolist(),
                       "phase_radius_rad": round(float(gap_radius), 12),
                       "cross_basis_read_counts": calibration.tolist(),
                       "minimum_overlap_probability_lower": round(float(calibration.min()/SHOTS-radius), 12),
                       "same_frame_then_transported_reader": picks})
    return {"transfer_and_following_word": [initial, following], "phase_gaps_rad": np.round(gaps, 12).tolist(),
            "same_charge_labs": panels}


def run():
    previous = json.loads(SOURCE.read_bytes())
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    result = []
    labs = [np.random.default_rng(seed) for seed in BANK_SEEDS]
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, destination, _ = reciprocal(center, slot, peers)
        _, booking = enroll(center, slot, peers)
        dates = booking["receiver_local_pass_numbers"]
        addresses, _, probabilities = zip(*offered_partner(peer, destination, set(dates)), strict=True)
        for address in sorted(set(addresses)):
            mask = np.asarray(addresses) == address
            selected = np.asarray(dates)[mask]
            populations = np.asarray(probabilities)[mask]
            case, = (case for case in previous["cases"] if case["peer_row"] == peer["reported_row"]
                     and case["marked_and_receiving_ports"] == [address, destination])
            assert case["held_appointments"] == len(selected)
            np.testing.assert_allclose(case["original_marked_clock_weights"], populations.mean(axis=0),
                                       atol=TOL, rtol=0)
            transitions, witness = frames(peer, destination, selected)
            result.append({"peer_row": peer["reported_row"], "original_and_final_marked_ports": [address, destination],
                           "appointments": len(selected), **compare(transitions, populations, witness, labs)})
    assert sum(row["appointments"] for row in result) == 1498
    return {"partner_receipt_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
            "starts_per_appointment": SHOTS, "seeds": list(BANK_SEEDS), "directions": result}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        REPORT.write_text(encoded)
    elif encoded != REPORT.read_text():
        raise SystemExit("Marked tag transport receipt differs from the replay")
    print("Verified the marked clock transfer, the next booked turns and both reference controls.")
