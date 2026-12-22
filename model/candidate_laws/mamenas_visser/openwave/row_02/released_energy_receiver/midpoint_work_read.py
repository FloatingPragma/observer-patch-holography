"""Compare readable groupings of the seven midpoint work-store records."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import coherent_store as meter


parent = meter.parent
energy = parent.energy
RECEIPT = Path(__file__).with_name("midpoint-work-read.json")
ZERO_PROBABILITY = 1e-20


def partitions(words):
    """Enumerate partitions as bit masks, starting each group at its least word."""
    if not words:
        yield ()
        return
    first = words & -words
    remaining = words ^ first
    subset = remaining
    while True:
        for suffix in partitions(remaining ^ subset):
            yield (first | subset, *suffix)
        if not subset:
            break
        subset = (subset - 1) & remaining


def midpoint_branches(turns):
    frames = meter.spectral_frames(turns)
    basis = energy.restrict(energy.tensor(frames))
    identity = np.eye(6)

    def in_basis(operation):
        return basis.conj().T @ operation @ basis

    align = in_basis(energy.restrict(energy.tensor(
        (identity, frames[2] @ frames[1].conj().T, identity)
    )))
    first, second = list(energy.booked_operations(turns))[:2]
    first_channels = (first[1], first[3] @ first[2])
    second_channels = (second[1], second[3] @ second[2])
    initial = np.eye(len(meter.ENERGY_LABELS))[:, energy.STARTS]
    shared, _ = meter.laws(frames, turns, "shared_store")
    resolved, _ = meter.laws(frames, turns, "read_store_after_alignment")
    probabilities, joint_arrivals = [], []
    words = None
    for i, first_contact in enumerate(first_channels):
        opened = in_basis(first_contact) @ initial
        forwarded = meter.step({meter.OFFSET: opened}, align, True)
        if words is None:
            words = tuple(sorted(forwarded))
        assert tuple(sorted(forwarded)) == words and len(words) == 7
        per_word = {}
        for word in words:
            exits = {}
            for j, second_contact in enumerate(second_channels):
                received = meter.step({word: forwarded[word]}, in_basis(second_contact), True)
                returned = meter.step(received, align.conj().T, True)
                exits.update({(j, end): wave for end, wave in returned.items()})
            per_word[word] = exits
        outcomes = sorted(set().union(*(exits.keys() for exits in per_word.values())))
        empty = np.zeros_like(opened)
        amplitudes = np.array([
            [per_word[word].get(outcome, empty) for outcome in outcomes]
            for word in words
        ])
        expected_shared = np.array([
            shared.get((i, j, None, end), empty.T).T for j, end in outcomes
        ])
        expected_resolved = np.array([
            [resolved.get((i, j, word, end), empty.T).T for j, end in outcomes]
            for word in words
        ])
        np.testing.assert_allclose(
            abs(amplitudes.sum(0))**2, expected_shared, atol=meter.TOL, rtol=0
        )
        np.testing.assert_allclose(
            abs(amplitudes)**2, expected_resolved, atol=meter.TOL, rtol=0
        )
        changed = np.array([end != meter.OFFSET for _, end in outcomes])
        arrived = energy.MARK == 2
        group_probabilities, group_arrivals = {}, {}
        for mask in range(1, 1 << len(words)):
            selected = [bool(mask & (1 << index)) for index in range(len(words))]
            p = abs(amplitudes[selected].sum(axis=0))**2
            group_probabilities[mask] = np.array([
                signal.sum(axis=(0, 1))
                for signal in (p, p[changed], p[:, arrived], p[changed][:, arrived])
            ])
            group_arrivals[mask] = p[:, arrived]
        probabilities.append(group_probabilities)
        joint_arrivals.append(group_arrivals)
    return words, probabilities, joint_arrivals, frames[0][3:, 3:]


def route_comparison(route, held):
    turns = tuple(parent.formation.rotation(*edge, parent.SATURATED) for edge in route["edges"])
    words, probabilities, joint_arrivals, frame = midpoint_branches(turns)
    weights = np.array([
        np.diag(frame.conj().T @ held[stop][route["ports"][0]] @ frame).real.clip(0)
        for stop in parent.STOPS
    ])
    np.testing.assert_allclose(weights.sum(1), 1, atol=meter.TOL, rtol=0)
    full = (1 << len(words)) - 1
    rows, clean_arrivals = [], []
    controls = {}
    for partition in partitions(full):
        groups = [
            [word for i, word in enumerate(words) if mask & (1 << i)]
            for mask in partition
        ]
        total, changed, arrival, changed_arrival = np.array([
            [by_sign[mask] for mask in partition] for by_sign in probabilities
        ]).sum(axis=1).transpose(1, 0, 2)
        np.testing.assert_allclose(total, 0.5, atol=meter.TOL, rtol=0)
        np.testing.assert_allclose(arrival, 0.125, atol=meter.TOL, rtol=0)
        held_changes = weights @ changed.sum(axis=0)
        held_arrival_changes = 4 * (weights @ changed_arrival.sum(axis=0))
        row = {
            "groups": groups,
            "held_returned_store_change_probabilities": held_changes.tolist(),
            "held_returned_store_change_given_arrival": held_arrival_changes.tolist(),
            "worst_source_returned_store_change_given_first_sign": float((2 * changed).max()),
            "worst_source_returned_store_change_given_first_sign_and_arrival":
                float((8 * changed_arrival).max()),
            "minimum_held_returned_store_change": float(held_changes.min()),
            "minimum_held_returned_store_change_given_arrival": float(held_arrival_changes.min()),
            "worst_source_returned_store_change_by_first_sign": (2 * changed).max(axis=1).tolist(),
        }
        if len(partition) == 1:
            controls["no_midpoint_read"] = row
            continue
        if len(partition) == len(words):
            controls["fully_resolved_midpoint_read"] = row
        if np.max(changed_arrival) < ZERO_PROBABILITY:
            total_variations, group_arrivals = [], []
            for by_sign in joint_arrivals:
                group_laws = np.array([by_sign[mask] for mask in partition])
                # Arrival probability conditional on the first sign is 1/4.
                total_variations.append(
                    4 * abs(group_laws.sum(0) - by_sign[full]).sum(axis=(0, 1))
                )
                group_arrivals.append(group_laws.sum(axis=(1, 2)).tolist())
            clean_arrivals.append({
                "groups": groups,
                "worst_terminal_arrival_TV_given_source_and_first_sign":
                    float(np.max(total_variations)),
                "joint_arrival_and_group_probabilities_by_first_sign_and_source": group_arrivals,
            })
        rows.append(row)
    arrival_reads = [
        row for row in rows
        if row["worst_source_returned_store_change_given_first_sign_and_arrival"] >= ZERO_PROBABILITY
    ]
    assert len(rows) == 876
    return {
        "ports": route["ports"],
        "midpoint_store_words": words,
        "held_stops": list(parent.STOPS),
        "held_source_line_probabilities": weights.tolist(),
        "total_partitions": len(rows) + 1,
        "minimum_held_store_change": min(rows, key=lambda row: row["minimum_held_returned_store_change"]),
        "least_worst_source_store_change": min(
            rows, key=lambda row: row["worst_source_returned_store_change_given_first_sign"]
        ),
        "least_worst_source_store_change_by_first_sign": [
            min(row["worst_source_returned_store_change_by_first_sign"][i] for row in rows)
            for i in range(2)
        ],
        "groups_that_preserve_store_on_arrival": clean_arrivals,
        "other_nontrivial_groupings": len(arrival_reads),
        "minimum_held_store_change_among_other_arrival_reads": min(
            arrival_reads, key=lambda row: row["minimum_held_returned_store_change_given_arrival"]
        ),
        "controls": controls,
    }


def run(center, topology):
    archived = json.loads(meter.REGISTERED.read_bytes())
    excerpt = parent.center_excerpt(center, topology)
    assert excerpt["archive_file_sha256"] == archived["center_records_sha256"]
    assert excerpt["topology_source_digest"] == archived["topology_sha256"]
    _, held = parent.replay_center(excerpt)
    root = Path(__file__).resolve().parents[6]
    paths = [
        Path(module.__file__).resolve()
        for module in (meter, parent, parent.energy, parent.formation, parent.law)
    ]
    paths.append(Path(parent.replay_center.__code__.co_filename).resolve())
    return {
        "archive_file_sha256": excerpt["archive_file_sha256"],
        "topology_source_digest": excerpt["topology_source_digest"],
        "route_receipt_sha256": sha256(meter.REGISTERED.read_bytes()).hexdigest(),
        "comparison_source_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "instrument_sources_sha256": {
            path.relative_to(root).as_posix(): sha256(path.read_bytes()).hexdigest() for path in paths
        },
        "prepared_ladder_words": meter.OFFSET,
        "numerical_zero_probability_threshold": ZERO_PROBABILITY,
        "routes": [route_comparison(route, held) for route in archived["selected"]],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("center_records", type=Path)
    parser.add_argument("topology", type=Path)
    parser.add_argument("--write", action="store_true")
    options = parser.parse_args()
    content = json.dumps(run(options.center_records, options.topology), separators=(",", ":")) + "\n"
    if options.write:
        RECEIPT.write_text(content)
    elif content != RECEIPT.read_text():
        raise ValueError("Midpoint work-read replay differs from its receipt")
    print("Verified every deterministic midpoint grouping on both registered routes.")
