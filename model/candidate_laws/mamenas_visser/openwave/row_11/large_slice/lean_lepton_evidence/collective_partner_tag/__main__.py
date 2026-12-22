"""Read the joint marked label at a common archived turn and its first unshared follow-up."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..marked_tag_transport.__main__ import REPORT as SOURCE
from ..neutral_current import archive, booked_words, law, reciprocal, recorded_owners, sim
from ..retained_host_rejection.__main__ import enroll


REPORT = Path(__file__).with_name("receipt.json")
SEEDS = (991019, 991031)
SHOTS = 2**19
TOL = 2e-12
LOG_BUDGET = log(2*256/.01)
SPECTATOR_CYCLE = np.roll(np.eye(3), 1, axis=0)


def joint_sectors(pair):
    """Return trace, antisymmetric and symmetric traceless coefficients."""
    trace = np.trace(pair) * np.eye(3) / 3
    odd = (pair - pair.T) / 2
    return trace, odd, pair - trace - odd


def read_sectors(pair):
    return np.array([np.linalg.norm(sector)**2 for sector in joint_sectors(pair)])


def appointments(peer):
    """Retain each booking's affected ports, word and pre-booking marked stocks."""
    marks = peer["sector_word"]
    stocks = np.repeat([[1., 0., 0.]], 12, axis=0)
    turns, starts = [], []
    for date, words in enumerate(booked_words(peer)):
        starts.append(len(turns))
        order = range(30) if date % 2 == 0 else range(29, -1, -1)
        for step in (*order, 30, 31, 32):
            if step < 30:
                ports = edge = law.LABELLING[step]
            else:
                port, edge = peer["gateways"][step - 30]
                ports = (port,)
            word = int(words[step])
            rotation = sim.rotation(*edge, word.bit_count())
            assert not np.any(rotation.imag)
            marked = rotation.real[3:, 3:]
            turns.append((date, step, ports, word, marked, stocks.copy()))
            for port in ports:
                if marks & (1 << port):
                    stocks[port] = marked @ stocks[port]
    starts.append(len(turns))
    return turns, starts


def predictions(peer, destination, dates):
    marks = peer["sector_word"]
    turns, starts = appointments(peer)
    cases = defaultdict(list)
    for date in dates:
        day = range(starts[date], starts[date+1])
        first = next(i for i in day if destination in turns[i][2])
        _, first_step, ports, first_word, turn, stocks = turns[first]
        partner, = set(ports) - {destination}
        assert first_step < 30 and marks & (1 << partner) and not marks & (1 << destination)
        # The previously calibrated transferred charge order has probability one half.
        held = turn @ stocks[partner]
        for i in range(first+1, day.stop):
            _, step, ports, word, common, stocks = turns[i]
            if destination not in ports:
                continue
            if step < 30:
                spectator, = set(ports) - {destination}
                if spectator != partner and marks & (1 << spectator):
                    reference = stocks[spectator]
                    break
            held = common @ held
        else:
            raise AssertionError(f"No shared marked service on pass {date}")
        pair_ports = {destination, spectator}
        unshared = next(turns[j] for j in range(i+1, len(turns)) if pair_ports.intersection(turns[j][2]))
        later_date, later_step, later_ports, later_word, later, _ = unshared
        assert len(pair_ports.intersection(later_ports)) == 1
        for rotation in (common, later):
            np.testing.assert_allclose(rotation.T @ rotation, np.eye(3), atol=TOL, rtol=0)
        pair = np.outer(held, reference)
        baseline = read_sectors(pair)
        changed = read_sectors(np.outer(held, SPECTATOR_CYCLE @ reference))
        shared, separate = [], []
        for selected in joint_sectors(pair):
            after = common @ selected @ common.T
            shared.append(read_sectors(after))
            separate.append(read_sectors(later @ after if destination in later_ports else after @ later.T))
        np.testing.assert_allclose(shared, np.diag(baseline), atol=TOL, rtol=0)
        np.testing.assert_allclose(np.sum(separate, axis=1), baseline, atol=TOL, rtol=0)
        words = [date, first_step, first_word, step, word, later_date, later_step, later_word]
        cases[(partner, spectator)].append((words, baseline, changed, shared, separate))
    return cases


def draw(rng, readings):
    readings = np.asarray(readings).reshape(len(readings), -1)
    np.testing.assert_allclose(readings.sum(axis=1), 1, atol=TOL, rtol=0)
    weights = np.rint(readings*5*10**12).astype(np.int64)
    rows = np.arange(len(weights))
    weights[rows, weights.argmax(axis=1)] += 5*10**12 - weights.sum(axis=1)
    full = np.column_stack((weights, np.full(len(weights), 5*10**12))) / 10**13
    counts = rng.multinomial(SHOTS, full)
    total = counts.sum(axis=0)
    return total[:-1], int(total[-1]), sha256(counts.astype("<i8").tobytes()).hexdigest()


def sampled_panel(cases, rng):
    _, baseline, changed, shared, separate = zip(*cases, strict=True)
    offered = len(cases)*SHOTS
    eps = sqrt(LOG_BUDGET/(2*offered)) + TOL
    banks = {}
    for label, readings in (("spectator_as_booked", baseline), ("spectator_cycled", changed),
                            ("shared_turn", shared), ("first_unshared_turn", separate)):
        counts, refused, digest = draw(rng, readings)
        arrivals = offered-refused
        acceptance = arrivals/offered
        assert abs(acceptance-.5) <= eps
        if counts.size == 9:
            counts = counts.reshape(3, 3)
            hits = arrivals - np.trace(counts)
            expected = np.asarray(readings).sum(axis=0)
            prediction = (expected.sum() - expected.trace()) / len(readings)
        else:
            hits = counts[0]
            prediction = np.mean(readings, axis=0)[0]
        fraction = hits/arrivals
        radius = (1+fraction)*eps/(acceptance-eps)
        assert abs(fraction-prediction) <= radius
        banks[label] = {"arrived_tag_counts": counts.tolist(), "other_charge_order": refused,
                        "mismatch_or_trace_fraction": float(fraction), "confidence_radius": float(radius),
                        "per_appointment_counts_sha256": digest}
    assert banks["shared_turn"]["mismatch_or_trace_fraction"] == 0
    unshared = banks["first_unshared_turn"]
    assert unshared["mismatch_or_trace_fraction"] > unshared["confidence_radius"]
    original, cycled = banks["spectator_as_booked"], banks["spectator_cycled"]
    difference = abs(original["mismatch_or_trace_fraction"] - cycled["mismatch_or_trace_fraction"])
    assert difference > original["confidence_radius"] + cycled["confidence_radius"]
    return banks


def run():
    prior = json.loads(SOURCE.read_bytes())
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    results = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, destination, _ = reciprocal(center, slot, peers)
        _, booking = enroll(center, slot, peers)
        dates = booking["receiver_local_pass_numbers"]
        for (partner, spectator), cases in sorted(predictions(peer, destination, dates).items()):
            original, = (row for row in prior["directions"] if row["peer_row"] == peer["reported_row"]
                         and row["original_and_final_marked_ports"] == [partner, destination])
            assert original["appointments"] == len(cases)
            words = np.array([case[0] for case in cases], dtype="<i8")
            results.append({"peer_row": peer["reported_row"], "arrival_partner_and_spectator":
                            [destination, partner, spectator], "appointments": len(cases),
                            "first_and_last_word_chain": words[[0, -1]].tolist(),
                            "all_word_chains_sha256": sha256(words.tobytes()).hexdigest(),
                            "reader_banks": [sampled_panel(cases, rng) for rng in labs]})
    assert sum(case["appointments"] for case in results) == 1498
    return {"marked_tag_transport_receipt_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
            "starts_per_appointment": SHOTS, "seeds": list(SEEDS), "directions": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        REPORT.write_text(encoded)
    elif encoded != REPORT.read_text():
        raise SystemExit("Collective partner tag receipt differs from the replay")
    print("Verified the shared tag, unshared-turn leakage, and spectator control.")
