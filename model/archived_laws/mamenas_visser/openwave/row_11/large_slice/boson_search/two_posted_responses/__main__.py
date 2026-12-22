"""Read the two-booking optical response on the held marked gateway."""

import argparse
from hashlib import sha256
import json
from math import cos, log, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank
from .. import photon_routes_held as held
from .. import photon_routes_replay as replay
from ..closed_return.__main__ import ARCHIVE, enroll
from ..posted_response_rank.__main__ import (
    ARMS, SHOTS, TOL, neg_probability, posting_slope, postings, source_controls,
)
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json")
SEEDS = (894097, 894101)


def intervening_turns(rays, date, addresses, tags, ports, internal, draw):
    """Rebuild local posts before the second external booking from archived inputs."""
    rays = rays.copy()
    words = np.empty((2, 30), dtype=np.uint8)
    turns = np.repeat(np.eye(3)[None], 2, axis=0)
    for index in range(30) if date % 2 == 0 else reversed(range(30)):
        left, right = law.LABELLING[index]
        overlap = np.sum(rays[:, left] * rays[:, right], axis=1)
        overlap *= tags[:, left] == tags[:, right]
        bits = draw(date, sim.INTERNAL, index, addresses, 8) < ((1-overlap**2)/2)[:, None]
        counts = bits.sum(axis=1)
        words[:, index] = np.packbits(bits, axis=1, bitorder="little")[:, 0]
        for port in (left, right):
            local = internal[index, counts, tags[:, port]]
            rays[:, port] = (local @ rays[:, port, :, None])[:, :, 0]
            for i in np.flatnonzero(ports == port):
                turns[i] = local[i] @ turns[i]
    return turns, rays[np.arange(2), ports], words


def model(donor, first_receiver, second_axes, receiver_hits):
    p = neg_probability(donor, first_receiver)
    qs = np.array([neg_probability(donor, axis) for axis in second_axes])
    first = postings(p)
    second = np.array([postings(q) for q in qs])
    joint = first[:, None] * second
    np.testing.assert_allclose(joint.sum(), 1, atol=TOL)
    means = [first @ receiver_hits[0], (joint * receiver_hits[1]).sum()]
    return p, qs, joint, np.array(means)


def pair_record(old, new, a, b, p, q, turns, local_turns, local_words, draw, link_slot, address, rngs, radius):
    first_word, first_right = old["word"], old["rays"][[a, b], [p, q]]
    second_word, second_right = new["word"], new["rays"][[a, b], [p, q]]
    n0, n1 = first_word.bit_count(), second_word.bit_count()
    donor, receiver = first_right @ turns[n0]
    np.testing.assert_allclose(
        (local_turns @ first_right[:, :, None])[:, :, 0], second_right @ turns[n1], atol=TOL, rtol=0
    )

    donor_post = local_turns[0] @ turns
    receiver_post = (local_turns[1] @ turns @ receiver)
    second_axes = (donor_post.transpose(0, 2, 1) @ receiver_post[:, :, None])[:, :, 0]
    first_hits = 1 - (turns @ receiver)[:, 0]**2
    second_hits = 1 - np.einsum("mj,nj->nm", turns[:, 0], receiver_post)**2
    hits = np.clip(first_hits, 0, 1), np.clip(second_hits, 0, 1)
    p0, q0, _, _ = model(donor, receiver, second_axes, hits)
    np.testing.assert_allclose([p0, q0[n0]], [old["minus"], new["minus"]], atol=TOL, rtol=0)
    assert postings(p0)[n0] > 0
    first_draws = draw(old["date"]-1, sim.EXTERNAL, link_slot, (address,), 8)[0]
    second_draws = draw(new["date"]-1, sim.EXTERNAL, link_slot, (address,), 8)[0]

    def word(probability, uniforms):
        return np.packbits(uniforms < probability, bitorder="little").item()

    assert word(p0, first_draws) == first_word and word(q0[n0], second_draws) == second_word
    changes, slopes = source_controls(donor, receiver)
    arms = [model(change, receiver, second_axes, hits) for change in changes]
    full_tape = []
    for live_p, live_qs, _, _ in arms:
        first_post = word(live_p, first_draws)
        full_tape.append([first_post, word(live_qs[first_post.bit_count()], second_draws)])
    assert full_tape[2][0] == full_tape[3][0] == first_word
    np.testing.assert_allclose(arms[2][3][0], arms[3][3][0], atol=TOL, rtol=0)
    common_axes = np.repeat(receiver[None], 9, axis=0)
    shared_turn = (local_turns[0] @ turns @ receiver)
    common_hits = hits[0], np.clip(1 - np.einsum("mj,nj->nm", turns[:, 0], shared_turn)**2, 0, 1)
    tied = [model(change, receiver, common_axes, common_hits) for change in changes[2:4]]
    np.testing.assert_allclose(tied[0][2], tied[1][2], atol=TOL, rtol=0)
    np.testing.assert_allclose(tied[0][3], tied[1][3], atol=TOL, rtol=0)

    # At fixed complete word, the actual receiving turn is independent of the
    # changed donor. The independent detector retains every conditioned law.
    post_first_receiver = turns[n0] @ receiver
    fixed_second_receiver = turns[n1] @ local_turns[1] @ post_first_receiver
    np.testing.assert_allclose(fixed_second_receiver, second_right[1], atol=TOL, rtol=0)
    fixed_means = [hits[0][n0], hits[1][n0, n1]]

    cosine = donor @ receiver
    polar = (receiver - cosine * donor) / sqrt(1 - cosine**2)
    tangents = np.stack((polar, np.cross(receiver, donor)))
    q_slopes = -(second_axes @ donor)[:, None] * (second_axes @ tangents.T)
    post_slopes = posting_slope(p0)
    second_post_slopes = np.array([posting_slope(q) for q in q0])
    first_detector_slope = hits[0] @ post_slopes
    second_by_first = np.sum(np.array([postings(q) for q in q0]) * hits[1], axis=1)
    second_detector_slopes = np.sum(second_post_slopes * hits[1], axis=1)
    moment_jacobian = np.stack((slopes, q_slopes[n0]))
    terminal_jacobian = np.stack((
        first_detector_slope * slopes,
        (second_by_first @ post_slopes) * slopes + (postings(p0) * second_detector_slopes) @ q_slopes,
    ))
    epsilon = 1e-5
    for direction, tangent in enumerate(tangents):
        length = np.linalg.norm(tangent)
        center = cos(epsilon * length) * donor
        shift = sin(epsilon * length) * tangent / length
        readings = []
        for perturbation in (center + shift, center - shift):
            chance, followup, _, detection = model(perturbation, receiver, second_axes, hits)
            readings.append(([chance, followup[n0]], detection))
        numerical = (np.array(readings[0]) - np.array(readings[1])) / (2 * epsilon)
        np.testing.assert_allclose(numerical, [moment_jacobian[:, direction], terminal_jacobian[:, direction]],
                                   atol=3e-8, rtol=0)

    exact = np.array([item[3] for item in arms])
    calibrated = [np.array([[item[0], item[1][n0]] for item in arms]), exact]
    samples = np.array([[rng.binomial(SHOTS, np.clip(setting, 0, 1))
                        for setting in calibrated] for rng in rngs])
    np.testing.assert_allclose(samples/SHOTS, np.broadcast_to(calibrated, samples.shape), atol=radius, rtol=0)
    return {
        "start_and_lags": [old["start"], old["lag"], new["lag"]],
        "native_words": [first_word, second_word],
        "intervening_local_words_by_owner": [row.tobytes().hex() for row in local_words],
        "ordinary_perturbed_words": full_tape,
        "arm_first_and_fixed_first_followup_minus_probabilities": np.round(calibrated[0], 12).tolist(),
        "arm_live_first_and_second_terminal_probabilities": np.round(exact, 12).tolist(),
        "fixed_words_terminal_probabilities": np.round(fixed_means, 12).tolist(),
        "two_minus_probability_minor": round(float(np.linalg.det(moment_jacobian)), 12),
        "two_terminal_probability_minor": round(float(np.linalg.det(terminal_jacobian)), 12),
        "banks_by_first_and_conditional_minus_read_or_unconditioned_terminal_read": samples.tolist(),
    }


def run():
    topology, source, cycle, _, sectors, _ = enroll()
    gateway = cycle[2]
    a, b, link_slot, _, p, q, active = topology["enrolled_links"][gateway]
    owners = topology["enrolled_owners"]
    assert active and sectors[2] == (1, 1)
    endpoints = [[owners[a]["row"], p], [owners[b]["row"], q]]
    assert endpoints == [[7961447, 10], [7961450, 8]]
    addresses = tuple(int(owners[i]["address"]) for i in (a, b))
    tags = (np.array([owners[i]["sector_word"] for i in (a, b)])[:, None] >> np.arange(12)) & 1
    ports = np.array([p, q])
    turns = rotation_bank(p, q)[:, 1]
    internal = np.array([rotation_bank(*edge) for edge in law.LABELLING])
    draw = sim.wide_draws(202)
    starts = tuple(s-1 for s in json.loads(held.DESIGN.read_bytes())["held_parked_sweeps"])
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    tests = 304 * 4 * len(ARMS) * len(SEEDS)
    radius = sqrt(log(2 * tests / .01) / (2 * SHOTS))
    pairs, old = [], None

    def compare(**appointment):
        nonlocal old
        fresh = {"start": appointment["start"], "lag": appointment["lag"],
                 "date": appointment["start"] + appointment["lag"],
                 "word": int(appointment["native"][gateway]), "rays": appointment["native_material"].copy(),
                 "minus": float(appointment["probabilities"][gateway])}
        if fresh["lag"]:
            local, inputs, words = intervening_turns(old["rays"][[a, b]], fresh["date"]-1, addresses,
                                                     tags, ports, internal, draw)
            np.testing.assert_allclose(inputs @ turns[fresh["word"].bit_count()].T,
                                       fresh["rays"][[a, b], [p, q]], atol=TOL, rtol=0)
            arguments = a, b, p, q, turns, local, words, draw, link_slot, addresses[0], rngs, radius
            pairs.append(pair_record(old, fresh, *arguments))
        old = fresh

    checked = replay.run(starts, record_booking=compare, topology=topology, source=source)
    assert len(pairs) == 304

    def resolved(panel):
        values = np.array(panel["banks_by_first_and_conditional_minus_read_or_unconditioned_terminal_read"]) / SHOTS
        contrasts = values[:, :, (0, 2), (0, 1)] - values[:, :, (1, 3), (0, 1)]
        return np.all(contrasts[0] * contrasts[1] > 0, axis=1) & np.all(abs(contrasts) > 2*radius, axis=(0, 2))

    separation = np.array([resolved(panel) for panel in pairs])
    assert separation.all(axis=1).any()
    return {
        "source_and_receiver": endpoints, "archive_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "archived_sign_bits": checked["original_distinct_comparison_bits_checked"],
        "archived_terminal_bits": checked["original_terminal_bits_checked"],
        "pairs_in_held_windows": len(pairs), "arm_order": list(ARMS), "bank_seeds": list(SEEDS),
        "shots_per_setting": SHOTS, "simultaneous_99_probability_halfwidth": radius,
        "two_directions_resolved_in_both_banks_by_minus_or_terminal_pair": separation.sum(axis=0).tolist(),
        "pairs_with_azimuth_second_word_changed": sum(x["ordinary_perturbed_words"][2][1] !=
                                                        x["ordinary_perturbed_words"][3][1] for x in pairs),
        "pairs": pairs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    receipt = run()
    if args.write:
        OUT.write_text(json.dumps(receipt, separators=(",", ":"), allow_nan=False)+"\n")
    else:
        verify(json.loads(OUT.read_bytes()), receipt)
    print("Both directions resolved by the two minus reads and the two native terminal reads:",
          receipt["two_directions_resolved_in_both_banks_by_minus_or_terminal_pair"])
