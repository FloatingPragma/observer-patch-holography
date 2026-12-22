"""Read both signs and the signed charge exchange on a two-appointment return."""

import argparse
from itertools import product
import json
from math import asin, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ..boson_search import photon_routes_replay as routes
from .neutral_phase_current import TOL, booked_arms, move_axis


OUT = Path(__file__).with_name("neutral-partner-return.json")
SHOTS = 2**18
SEEDS = (842083, 842091)
CALIBRATION_SEEDS = (842117, 842123)
WORDS = tuple(product((1, -1), repeat=2))
EXCHANGED = (slice(3, 6), slice(0, 3))
STAYED = (slice(0, 3), slice(3, 6))
SCORE = np.array([x for s, t in WORDS for x in (0, s*t)])


def enroll():
    _, _, _, second_turns, first_archive = booked_arms()
    row, moving = first_archive["receiver_row_port"]
    partner = first_archive["marked_partner_port"]
    pair = tuple(sorted((moving, partner)))
    seam = law.LABELLING.index(pair)
    assert pair == tuple(first_archive["first_receiving_seam_following_sweep"])
    assert all(not {moving, partner}.intersection(edge) for edge in law.LABELLING[seam+1:])
    topology = json.loads(routes.CENSUS.read_text())
    owners = topology["enrolled_owners"]
    captured = routes.baseline_words(json.loads(routes.SOURCE.read_text()), owners)
    owner_index, = [i for i, owner in enumerate(owners) if owner["row"] == row]
    involved = [edge for edge in topology["enrolled_links"] if owner_index in edge[:2]]
    assert len(involved) == 3
    active, = [edge for edge in involved if edge[6]]
    a, b, left_slot, right_slot, p, q, _ = active
    endpoint = p if a == owner_index else q
    assert endpoint == moving and partner not in [edge[4 if edge[0] == owner_index else 5] for edge in involved]
    for edge in involved:
        if not edge[6]:
            for k in range(9):
                np.testing.assert_allclose(sim.rotation(*edge[4:6], k), np.eye(6), atol=TOL, rtol=0)
    gateway_byte = int(captured[1][0][a, 30+left_slot])
    assert gateway_byte == int(captured[1][0][b, 30+right_slot]) == first_archive["archive_shared_byte"]
    first_byte = int(captured[1][0][owner_index, seam])
    second_byte = first_archive["original_second_booking_byte"]
    booking_turn = sim.rotation(*pair, first_byte.bit_count())
    gateway_turn = sim.rotation(p, q, gateway_byte.bit_count())
    second_turn = second_turns[second_byte.bit_count()]
    receipt = {"owner_row": row, "internal_ports": list(pair), "sweep_1_and_2_internal_bytes": [first_byte, second_byte],
               "intervening_gateway_ports": [p, q], "intervening_gateway_byte": gateway_byte,
               "archive_inputs": first_archive}
    return booking_turn, gateway_turn, second_turn, receipt


def axes(turn):
    values, vectors = np.linalg.eig(turn)
    index = [int(np.argmax(values.imag)), int(np.argmin(values.imag))]
    phases = np.angle(values[index])
    assert phases[0] > TOL
    np.testing.assert_allclose(phases, -phases[::-1], atol=TOL, rtol=0)
    out = vectors[:, index]
    np.testing.assert_allclose(out.conj().T @ out, np.eye(2), atol=TOL, rtol=0)
    pole = vectors[:, int(np.argmin(abs(values - 1)))]
    np.testing.assert_allclose(turn @ pole, pole, atol=TOL, rtol=0)
    np.testing.assert_allclose(out.conj().T @ pole, 0, atol=TOL, rtol=0)
    return out, phases, pole


def calibration(turns, directions):
    """Separate Ramsey banks on the same recorded gateway turn and two sectors."""
    meter = []
    for turn, (circles, phases, pole) in zip(turns, directions, strict=True):
        rotated = turn @ (pole + circles[:, 0]) / sqrt(2)
        analyzers = [(pole + phase * circles[:, 0]) / sqrt(2) for phase in (1, 1j)]
        probabilities = np.array([abs(np.vdot(reader, rotated))**2 for reader in analyzers])
        np.testing.assert_allclose(2*probabilities-1, [np.cos(phases[0]), np.sin(phases[0])],
                                   atol=TOL, rtol=0)
        meter.append(probabilities)
    radius = sqrt(log(2 * 8 / .005) / (2 * SHOTS))
    phase_radius = asin(2 * sqrt(2) * radius)
    counts = np.array([np.random.default_rng(s).binomial(SHOTS, meter) for s in CALIBRATION_SEEDS])
    quadratures = 2 * counts / SHOTS - 1
    phases = np.arctan2(quadratures[:, :, 1], quadratures[:, :, 0])
    assert np.max(abs(phases - np.array([d[1][0] for d in directions]))) < phase_radius
    return {"bank_seeds": CALIBRATION_SEEDS, "phase_margin_rad": round(phase_radius, 12),
            "counts_by_station_sector_quadrature": counts.tolist(),
            "positive_phase_by_station": np.round(phases, 12).tolist()}


def comparison(panel, launch, first, transport, second):
    result = []
    for sign1, sign2 in WORDS:
        if panel == "ordinary_first":
            branches = [launch / sqrt(2)]  # Each mixed calibration sign is fair.
        elif panel == "copied_route":
            branches = [launch / 2, sign1 * launch.T / 2]
        else:
            branches = [(launch + sign1 * launch.T) / 2]
        probs = np.zeros(2)
        for branch in branches:
            delay = move_axis(move_axis(branch, first, 0), first, 1)
            delay = move_axis(delay, transport, 0)
            read = (delay + sign2 * delay.T) / 2
            read = move_axis(move_axis(read, second, 0), second, 1)
            captured = [np.linalg.norm(read[sectors])**2 for sectors in (STAYED, EXCHANGED)]
            if panel == "blank":
                assert sum(captured) < TOL
                probs[0] += np.linalg.norm(read)**2
            else:
                probs += captured
        result.extend(probs.tolist())
    result = np.asarray(result)
    np.testing.assert_allclose(result.sum(), 1, atol=TOL, rtol=0)
    return result


def run():
    first, transit, second, booking = enroll()
    blocks = transit[:3, :3], transit[3:, 3:]
    directions = [axes(block) for block in blocks]
    (clear, clear_phases, _), (mark, mark_phases, _) = directions
    expected = np.cos(clear_phases[:, None] - mark_phases[None, :]) / 2
    rng = [np.random.default_rng(seed) for seed in SEEDS]
    panels = {}
    margin = sqrt(2 * log(2 * 5 * 4 * len(SEEDS) / .005) / SHOTS)
    for name in ("retained", "copied_route", "parked_gateway", "ordinary_first", "blank"):
        rows = []
        for i, j in product(range(2), repeat=2):
            u = first[:3, :3].conj().T @ clear[:, i]
            v = first[3:, 3:].conj().T @ mark[:, j]
            launch = np.zeros((6, 6), complex)
            if name == "blank":
                launch[:3, :3] = np.outer(u, u)
            else:
                launch[:3, 3:] = np.outer(u, v)
            gate = np.eye(6) if name == "parked_gateway" else transit
            p = comparison(name, launch, first, gate, second)
            score = float(SCORE @ p)
            target = expected[i, j] if name == "retained" else 0.5 if name == "parked_gateway" else 0.
            np.testing.assert_allclose(score, target, atol=TOL, rtol=0)
            np.testing.assert_allclose(p[1::2].sum(), 0 if name == "blank" else .5, atol=TOL, rtol=0)
            counts = np.asarray([lab.multinomial(SHOTS, p / p.sum()) for lab in rng])
            reading = counts @ SCORE / SHOTS
            assert max(abs(reading-score)) < margin
            rows.append({"neutral_and_partner_tags": [i, j], "outcome_probabilities": np.round(p, 12).tolist(),
                         "signed_exchange_score": round(score, 12), "two_readout_banks": counts.tolist(),
                         "score_by_bank": reading.tolist()})
        panels[name] = rows
    banks = panels["retained"]
    contrasts = np.asarray([banks[i]["score_by_bank"] for i in (0, 3)]).mean(axis=0)
    contrasts -= np.asarray([banks[i]["score_by_bank"] for i in (1, 2)]).mean(axis=0)
    assert min(contrasts) > 2 * margin
    return {"booking": booking, "quadrature_row_order": [list(x) for x in WORDS],
            "per_word_outcomes": ["no_forward_exchange", "one_mark_forward"],
            "clear_and_marked_gateway_eigenphases_rad": np.round([clear_phases, mark_phases], 12).tolist(),
            "independent_gateway_ramsey_calibration": calibration(blocks, directions),
            "shots_per_readout_bank_and_setting": SHOTS, "bank_seeds": SEEDS,
            "simultaneous_99_score_margin": round(margin, 12), "matched_minus_crossed_score_by_bank": contrasts.tolist(),
            "sequential_interaction_panels": panels}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    record = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        OUT.write_text(record)
    elif json.loads(record) != json.loads(OUT.read_text()):
        raise SystemExit("Neutral return did not reproduce the independent observer receipts")
    print("Verified same-event marks, both parity signs and the calibrated tag contrast.")
