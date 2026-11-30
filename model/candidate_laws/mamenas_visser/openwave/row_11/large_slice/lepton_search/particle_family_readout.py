"""Compare anonymous orbital and directional-role assignments across all enrolled marked gateways."""

import argparse
from collections import Counter
import gzip
from hashlib import sha256
from itertools import permutations
import json
from math import comb
from pathlib import Path

import numpy as np

from . import singleton_roles as roles


def two_readers(probability):
    """Probabilities of 0, 1 or 2 terminal clicks at one endpoint."""
    return np.array([(1 - probability) ** 2, 2 * probability * (1 - probability), probability**2])


def compare(pair, source_frame, reference):
    minus = np.clip((1 - (reference @ source_frame) ** 2) / 2, 0, 1)
    joint = np.zeros((3, 3, 3))  # source count, receiver count, input orbital
    tag_with_peer = np.zeros((3, 3, 3))  # peer analyzer axis, source terminal tag, launch tag
    remote = np.zeros((3, 3))
    for n in range(9):
        weight = comb(8, n) * minus**n * (1 - minus) ** (8 - n)
        turn = roles.sim.rotation(*pair, n)[3:, 3:].real
        tag = (turn @ source_frame) ** 2
        source_click = np.clip(1 - tag[0], 0, 1)
        peer_click = np.clip(1 - (turn @ reference) ** 2, 0, 1)
        joint += np.einsum("ai,b,i->abi", two_readers(source_click), two_readers(peer_click[0]), weight)
        tag_with_peer += np.einsum("ji,i,a->aji", tag, weight, peer_click)
        remote += np.outer(peer_click, weight)
    np.testing.assert_allclose(joint.sum(axis=(0, 1)), np.ones(3), atol=2e-13)
    orders = []
    for table, rates in zip(tag_with_peer, remote, strict=True):
        margin, ranked = roles.direction(table)
        order = (
            "".join("XYZ"[i] for i in ranked)
            if margin > 1e-10 and min(np.diff(np.sort(rates))) > 1e-10
            else None
        )
        orders.append(order)
    return joint, orders


def decoded(likelihood):
    candidates = np.flatnonzero(likelihood >= likelihood.max() - 1e-12)
    return "XYZ"[candidates[0]] if len(candidates) == 1 else "tie"


def run(topology_path, sweep_clicks):
    directory = roles.HERE
    donors = json.loads(gzip.decompress((directory / "archive-donors.json.gz").read_bytes()))
    enrollment = json.loads((directory / "archive-enrollment.json").read_bytes())
    audit = json.loads((directory / "singleton-roles.json").read_bytes())
    selected = [
        d
        for d in donors
        if d["marked_gateway"]
        and d["marked_gateway"]["receiver_in_reported_core"]
        and not d["marked_gateway"]["receiver_clear"]
    ]
    a = {int(d["owner"]) for d in selected}
    b = {int(d["marked_gateway"]["receiver"]) for d in selected}
    owners = sorted(a | b)
    lookup = {owner: i for i, owner in enumerate(owners)}
    words, _, frames = roles.first_internal(owners)
    layout = roles.get_topology(topology_path, enrollment["topology_digest"])
    radius = json.loads(roles.excerpt.RUN.read_bytes())["summary"]["radius"]
    core = np.flatnonzero(layout.distance <= radius)
    labels = layout.address_suffixes.view(">u4").ravel()
    base = int(layout.meta["address_base"])
    nodes = np.searchsorted(labels, [owner - base for owner in owners])
    rows = np.searchsorted(core, nodes)
    np.testing.assert_array_equal(core[rows], nodes)
    np.testing.assert_array_equal(labels[nodes], [owner - base for owner in owners])
    payload = sweep_clicks.read_bytes()
    if sha256(payload).hexdigest() != audit["first_sweep_click_sha256"]:
        raise ValueError("Different first-sweep original reader words")
    clicks = np.frombuffer(payload, dtype="<u2").reshape(len(core), 2)
    labels_out = ("X", "Y", "Z", "tie")
    role_counts = Counter()
    terminal_by_peer_axis = [Counter() for _ in range(3)]
    held_calls = Counter()
    expected_calls = np.zeros((3, 4))
    target = {}
    for d in selected:
        gate = d["marked_gateway"]
        a, b = int(d["owner"]), int(gate["receiver"])
        ia, ib = lookup[a], lookup[b]
        p, q = d["marked_port"], gate["receiver_port"]
        assert words[ia] == 1 << p and (int(words[ib]) >> q) & 1
        pair = (p, q) if a < b else (q, p)
        probabilities, orders = compare(pair, frames[ia, p], frames[ib, q, :, 0])
        role = orders[0]
        if role:
            role_counts[role] += 1
            for counts, order in zip(terminal_by_peer_axis, orders, strict=True):
                counts[order[0] if order else "unresolved"] += 1
        for likelihood in probabilities.reshape(9, 3):
            expected_calls[:, labels_out.index(decoded(likelihood))] += likelihood
        i = int(((clicks[rows[ia]] >> p) & 1).sum())
        j = int(((clicks[rows[ib]] >> q) & 1).sum())
        likelihood = probabilities[i, j]
        held_calls[decoded(likelihood)] += 1
        if rows[ia] == 6396870:
            target = {
                "source_row_port": [int(rows[ia]), p],
                "peer_row_port": [int(rows[ib]), q],
                "original_click_counts_source_peer": [i, j],
                "likelihood_given_X_Y_Z": likelihood.tolist(),
                "decoded_launch": decoded(likelihood),
                "terminal_middle_upper_tag_order": role,
                "orders_for_peer_analyzers_X_Y_Z": orders,
            }
    n = len(selected)
    assert (
        n == audit["marked_core_gateway"]
        and sum(role_counts.values()) == audit["peer_click_and_three_directed_same_arrival_tag_pairs"]
    )
    assert target["terminal_middle_upper_tag_order"] == "XYZ"
    expected_calls /= n
    np.testing.assert_allclose(expected_calls.sum(axis=1), np.ones(3), atol=1e-12)
    return {
        "marked_core_gateways": n,
        "original_two_station_endpoint_bits": 4 * n,
        "original_launch": "X",
        "classified_levels": list(labels_out),
        "original_first_sweep_calls": {k: held_calls[k] for k in labels_out},
        "expected_call_fractions_for_each_anonymous_input": expected_calls.round(8).tolist(),
        "strict_terminal_middle_upper_orders": {
            "".join(k): role_counts["".join(k)] for k in permutations("XYZ")
        },
        "terminal_role_on_same_X_selected_gates_for_peer_analyzers_X_Y_Z": terminal_by_peer_axis,
        "enrolled_singleton": target,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("sweep_one_clicks", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.topology, args.sweep_one_clicks), indent=2, allow_nan=False))
