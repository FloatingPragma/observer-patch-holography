"""Read the original clear orbital on a retained charge exchange on both central links."""

import argparse
from hashlib import sha256
import json
from math import log, sqrt
from pathlib import Path

import numpy as np

from ..neutral_current import archive, booked_words, law, port_frames, reciprocal, recorded_owners, sim
from ..neutral_partner_return import WORDS


RECEIPT = Path(__file__).with_name("receipt.json")
BANK_SEEDS = (971237, 971251)
SOURCE_SEED = 971219
SHOTS = 2**16
TOL = 2e-12
MODES = ("retained_both", "copy_first_route", "copy_clear_orbital",
         "ordinary_first", "ordinary_second", "host_blank")
SIGNS = np.array(WORDS)[:, 0][None, :]


def enroll(center, slot, peers):
    source_port, pair = center["gateways"][slot]
    peer, port, back = reciprocal(center, slot, peers)
    assert not peer["sector_word"] & (1 << port)
    archive.replay_owner(peer)
    assert all(np.allclose(sim.rotation(*pair, k), np.eye(6), atol=TOL, rtol=0) for k in range(9))
    first = booked_words(center)[:, 30 + slot]
    bank = booked_words(peer)
    np.testing.assert_array_equal(first, bank[:, 30 + back])
    draw = sim.wide_draws(202)
    seams = [i for i, edge in enumerate(law.LABELLING) if port in edge]
    dates, selected_words, turns = [], [], []
    source_frame, peer_frame = port_frames(center, source_port), port_frames(peer, port)
    overlap = np.einsum("ti,ti->t", source_frame[:, :, 0], peer_frame[:, :, 0])
    for date, (word, cosine) in enumerate(zip(first, overlap, strict=True)):
        leader, leader_slot = min((int(center["owner"]), slot), (int(peer["owner"]), back))
        rnd = draw(date, sim.EXTERNAL, leader_slot, (leader,), sim.SHOTS)[0]
        np.testing.assert_equal(np.packbits(rnd < (1 - cosine**2)/2, bitorder="little")[0], word)
    for date in range(1, len(bank)):
        seam = seams[-1] if date % 2 else seams[0]
        p, q = law.LABELLING[seam]
        partner = p if q == port else q
        if not peer["sector_word"] & (1 << partner):
            continue
        current = int(bank[date, seam])
        rnd = draw(date, sim.INTERNAL, seam, (int(peer["owner"]),), sim.SHOTS)[0]
        np.testing.assert_equal(np.packbits(rnd < .5, bitorder="little")[0], current)
        dates.append(date)
        selected_words.append([int(first[date - 1]), current, partner])
        turns.append(sim.rotation(p, q, current.bit_count())[:3, :3].real)
    frames = peer_frame[np.asarray(dates) - 1]
    source = source_frame[np.asarray(dates) - 1, :, 0]
    output_axes = np.asarray(turns) @ frames
    output_source = np.einsum("tij,tj->ti", turns, source)
    coordinates = np.einsum("tij,ti->tj", frames, source)
    np.testing.assert_allclose(np.einsum("tij,ti->tj", output_axes, output_source), coordinates,
                               atol=TOL, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(coordinates, axis=1), 1, atol=TOL, rtol=0)
    return coordinates, {
        "center_peer_ports": [source_port, port], "peer_row": peer["reported_row"],
        "original_words_sha256": sha256(np.array(selected_words, dtype=np.uint8).tobytes()).hexdigest(),
        "receiver_local_pass_numbers": dates,
        "clear_partner_offers": len(first) - 1 - len(dates), "archive_end": 1,
    }


def laws(coordinates, mode):
    a, u, v = coordinates.T[:, :, None]
    if mode == "host_blank":
        a, u, v = np.ones_like(a), np.zeros_like(u), np.zeros_like(v)
    sign_probability = (1 + SIGNS * a**2) / 4
    if mode == "copy_first_route":
        sign_probability = np.full_like(sign_probability, .25)
    moved = np.zeros_like(sign_probability) if mode == "ordinary_second" else sign_probability / 2
    if mode in ("ordinary_first", "ordinary_second"):
        plus, minus = np.zeros_like(moved), np.zeros_like(moved)
    elif mode == "copy_clear_orbital":
        plus = minus = np.broadcast_to((u**2 + v**2)/32, moved.shape)
    else:
        plus = np.broadcast_to((u + v)**2/32, moved.shape)
        minus = np.broadcast_to((u - v)**2/32, moved.shape)
    outcomes = np.stack((plus, minus, moved - plus - minus, sign_probability - moved), axis=-1)
    np.testing.assert_allclose(outcomes.sum(axis=(1, 2)), 1, atol=TOL, rtol=0)
    assert outcomes.min() >= -TOL
    return np.clip(outcomes, 0, None)


def verify_retention(coordinates, records):
    host = np.array([1., 0., 0.])
    prepared = coordinates[:, None, :, None] * host
    first = (prepared + SIGNS[:, :, None, None] * prepared.swapaxes(-1, -2))/2
    # The signed second comparison routes the clear member into the marked
    # port on the selected charge event. Both second signs have magnitude 1/2.
    moved = first / 2
    clear_output = moved[:, :, 0, 1:]
    analyzers = np.array([[1., 1.], [1., -1.]])/sqrt(2)
    np.testing.assert_allclose(abs(clear_output @ analyzers)**2, records[:, :, :2], atol=TOL, rtol=0)
    np.testing.assert_allclose(
        (abs(moved)**2).sum(axis=(-2, -1)), records[:, :, :3].sum(axis=-1), atol=TOL, rtol=0,
    )


def compare(coordinates, seed):
    verify_retention(coordinates, laws(coordinates, "retained_both"))
    _, u, v = coordinates.T
    phase_prob = np.stack(((u + v)**2/2, (u - v)**2/2), axis=1)
    total = len(coordinates)*SHOTS
    prob = np.clip(np.column_stack((phase_prob, 1 - phase_prob.sum(axis=1))), 0, 1)
    own = np.random.default_rng(SOURCE_SEED + seed).multinomial(SHOTS, prob)
    lock = np.where(own[:, 0] >= own[:, 1], 1, -1)
    banks = [np.random.default_rng(s + seed) for s in BANK_SEEDS]
    weight = np.array([1, -1, 0, 0])
    radius = sqrt(2*log(2*2*len(MODES)*len(banks)/.01)/total)
    panels = {}
    for mode in MODES:
        full = laws(coordinates, mode)
        joint = full.sum(axis=(0, 1))/len(coordinates)
        prediction = float(lock @ (full.sum(axis=1) @ weight)/len(lock))
        reads = []
        for rng in banks:
            sample = rng.multinomial(SHOTS, full.reshape(-1, 16)).reshape(full.shape)
            counted = float(lock @ (sample.sum(axis=1) @ weight)/total)
            assert abs(counted - prediction) <= radius
            if mode in ("retained_both", "copy_first_route"):
                assert counted > radius
            reads.append({"counts_by_signs_then_terminal_outputs": sample.sum(axis=0).tolist(),
                          "signed_quadrature_per_start": round(counted, 12)})
        panels[mode] = {"exact_tag_per_start": round(float(joint[:2].sum()), 12),
                        "exact_charge_exchange_per_start": round(float(joint[:3].sum()), 12),
                        "phase_prediction_per_start": round(prediction, 12), "banks": reads}
    live, copied = panels["retained_both"], panels["copy_first_route"]
    for key in ("exact_tag_per_start", "phase_prediction_per_start"):
        assert live[key] == copied[key]
    assert panels["copy_clear_orbital"]["exact_tag_per_start"] == live["exact_tag_per_start"]
    assert panels["copy_clear_orbital"]["phase_prediction_per_start"] == 0
    assert all(panels[mode]["exact_tag_per_start"] == 0 for mode in MODES[-3:])
    return {"offers_per_appointment_per_setting": SHOTS, "simultaneous_radius": round(radius, 12),
            "source_quadrature_counts_sha256": sha256(np.ascontiguousarray(own, dtype="<i8").tobytes()).hexdigest(),
            "controls": panels}


def run():
    center, *peers = recorded_owners()
    archive.replay_owner(center)
    results = []
    for slot, (port, _) in enumerate(center["gateways"]):
        if center["sector_word"] & (1 << port):
            continue
        coords, note = enroll(center, slot, peers)
        results.append({**note, **compare(coords, slot)})
    assert sorted(len(result["receiver_local_pass_numbers"]) for result in results) == [499, 999]
    return {"original_bank_sha256": sha256(archive.RECEIPT.read_bytes()).hexdigest(),
            "source_row": center["reported_row"], "bank_seeds": list(BANK_SEEDS), "source_seed": SOURCE_SEED,
            "sign_order": [list(word) for word in WORDS],
            "terminal_order": ["plus_tag", "minus_tag", "untagged_mark_transfer", "no_mark_transfer"],
            "links": results}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report = run()
    if args.write:
        RECEIPT.write_text(json.dumps(report, separators=(",", ":"), allow_nan=False) + "\n")
    elif report != json.loads(RECEIPT.read_bytes()):
        raise SystemExit("Retained host-rejection receipt differs from the replay")
    print("Verified both original observer links, signed transfers and host and copying controls.")
