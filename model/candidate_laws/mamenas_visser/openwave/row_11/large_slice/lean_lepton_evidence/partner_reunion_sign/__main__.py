"""Compare the marked arrival and spectator at the next common booking."""

import argparse
from collections import defaultdict
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..collective_partner_tag.__main__ import (
    REPORT as SOURCE, SHOTS, TOL, appointments, draw, joint_sectors,
)
from ..neutral_current import archive, reciprocal, recorded_owners
from ..retained_host_rejection.__main__ import enroll


REPORT = Path(__file__).with_name("receipt.json")
SEEDS = (992981, 992993)
METERS = ("receiver_self_plus", "spectator_self_plus", "booked_cross_minus", "matched_cross_minus")
IDEAL = np.array([[2/3, 3/4, 3/4], [2/3, 3/4, 3/4], [0, 1, 0]])


def self_plus(pair):
    """Two independent copies at each port give the local purity read."""
    weight = np.linalg.norm(pair)**2
    left = pair @ pair.T / weight
    right = pair.T @ pair / weight
    return (1 + np.array([np.trace(left @ left), np.trace(right @ right)])) / 2


def cross_minus(pair):
    return np.linalg.norm((pair - pair.T)/2)**2 / np.linalg.norm(pair)**2


def reunion_reads(turns, first_shared, pair_ports, prepared):
    arrival, spectator = pair_ports
    arrival_clock, spectator_clock = np.eye(3), np.eye(3)
    separates = 0
    for date, step, ports, word, rotation, _ in turns[first_shared:]:
        common = arrival in ports and spectator in ports
        if common and separates:
            reunion = [date, step, word]
            break
        if arrival in ports:
            arrival_clock = rotation @ arrival_clock
        if spectator in ports:
            spectator_clock = rotation @ spectator_clock
        separates += (arrival in ports) != (spectator in ports)
    else:
        return None
    relative = arrival_clock @ spectator_clock.T
    for clock in (arrival_clock, spectator_clock, relative):
        np.testing.assert_allclose(clock.T @ clock, np.eye(3), atol=TOL, rtol=0)
    predictions = []
    weights = []
    for stock in joint_sectors(prepared):
        weight = np.linalg.norm(stock)**2
        assert weight > TOL
        received = arrival_clock @ stock @ spectator_clock.T
        matching = received @ relative.T
        np.testing.assert_allclose(matching, arrival_clock @ stock @ arrival_clock.T, atol=TOL, rtol=0)
        np.testing.assert_allclose(self_plus(stock), self_plus(received), atol=TOL, rtol=0)
        weights.append(weight)
        predictions.append([*self_plus(received), cross_minus(received), cross_minus(matching)])
    rates = np.array(predictions).T
    np.testing.assert_allclose(rates[[0, 1, 3]], IDEAL, atol=TOL, rtol=0)
    return reunion + [separates], weights, rates


def gather(peer, receiver, dates):
    turns, starts = appointments(peer)
    marks = peer["sector_word"]
    cases = defaultdict(list)
    for date in dates:
        start, stop = starts[date:date+2]
        transfer = next(i for i in range(start, stop) if receiver in turns[i][2])
        _, step, ports, word, transform, stocks = turns[transfer]
        partner, = set(ports) - {receiver}
        assert marks & (1 << partner) and not marks & (1 << receiver)
        marked = transform @ stocks[partner]
        for common in range(transfer+1, stop):
            _, next_step, ports, next_word, transform, stocks = turns[common]
            if receiver not in ports:
                continue
            if next_step < 30:
                spectator, = set(ports) - {receiver}
                if spectator != partner and marks & (1 << spectator):
                    break
            marked = transform @ marked
        else:
            raise AssertionError(f"No common turn on pass {date}")
        pair = (receiver, spectator)
        unshared = next((item for item in turns[common+1:stop] if set(pair).intersection(item[2])), None)
        assert unshared is not None and len(set(pair).intersection(unshared[2])) == 1
        base_words = [date, step, word, next_step, next_word, unshared[0], unshared[1], unshared[3]]
        readings = reunion_reads(turns, common, pair, np.outer(marked, stocks[spectator]))
        cases[(partner, spectator)].append((base_words, readings))
    return cases


def sampled_panel(weights, predictions, rng):
    offered = len(weights)*SHOTS
    eps = sqrt(log(2*256/.01)/(2*offered)) + TOL
    panels = {}
    for index, meter in enumerate(METERS):
        rates = predictions[:, index]
        joint = weights[:, :, None] * np.stack((1-rates, rates), axis=-1)
        counts, refused, fingerprint = draw(rng, joint)
        counts = counts.reshape(3, 2)
        seen = counts.sum(axis=1)
        frequency = counts[:, 1]/seen
        radius = (1+frequency)*eps/(seen/offered-eps)
        theory = (weights*rates).sum(axis=0)/weights.sum(axis=0)
        assert abs(refused/offered-.5) <= eps
        np.testing.assert_array_less(abs(frequency-theory), radius)
        if index < 2:
            assert frequency[0]+radius[0] < min(frequency[1:]-radius[1:])
        elif index == 2:
            assert 1-frequency[1] > radius[1] and min(frequency[[0, 2]]-radius[[0, 2]]) > 0
        else:
            np.testing.assert_array_equal(frequency, [0, 1, 0])
        panels[meter] = {"arrived_counts_by_label": counts.tolist(), "other_charge_order": refused,
                         "measured_click_fractions": frequency.tolist(),
                         "simultaneous_radii": radius.tolist(), "per_date_counts_sha256": fingerprint}
    return panels


def run():
    previous = json.loads(SOURCE.read_bytes())
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    labs = [np.random.default_rng(seed) for seed in SEEDS]
    output = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        peer, receiver, _ = reciprocal(center, slot, peers)
        _, booking = enroll(center, slot, peers)
        for (partner, spectator), cases in sorted(
                gather(peer, receiver, booking["receiver_local_pass_numbers"]).items()):
            ports = [receiver, partner, spectator]
            expected, = (row for row in previous["directions"] if row["peer_row"] == peer["reported_row"]
                         and row["arrival_partner_and_spectator"] == ports)
            original = np.array([word for word, _ in cases], dtype="<i8")
            assert sha256(original.tobytes()).hexdigest() == expected["all_word_chains_sha256"]
            words, weights, predictions = zip(*(reading for _, reading in cases if reading is not None), strict=True)
            digest = sha256(np.array(words, dtype="<i8").tobytes()).hexdigest()
            output.append({"peer_row": peer["reported_row"], "arrival_partner_and_spectator": ports,
                           "original_appointments": len(cases), "reunion_appointments": len(words),
                           "past_archive_end": [word[0] for word, reading in cases if reading is None],
                           "first_and_last_reunions": [words[0], words[-1]], "all_reunions_sha256": digest,
                           "reader_banks": [sampled_panel(np.array(weights), np.array(predictions), rng)
                                            for rng in labs]})
    assert sum(case["original_appointments"] for case in output) == 1498
    return {"original_tag_receipt_sha256": sha256(SOURCE.read_bytes()).hexdigest(),
            "offers_per_appointment_per_meter": SHOTS, "seeds": list(SEEDS), "directions": output}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(run(), separators=(",", ":"), allow_nan=False) + "\n"
    if args.write:
        REPORT.write_text(encoded)
    elif encoded != REPORT.read_text():
        raise SystemExit("Partner reunion receipt differs from the replay")
    print("Verified booked reunion signs, local purity tags and the matched cross comparator.")
