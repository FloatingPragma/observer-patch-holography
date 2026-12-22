"""Enroll active bridges of the agreed quadrupole nominees and replay selected appointments."""

import argparse
import json
from math import comb
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from ...row_11.large_slice.family_assignment_screen import HERE, pinned_words
from ...row_11.large_slice.lepton_search.shortlist_held_arrivals import get_topology


def run(paths, topology_path, first_clear=False):
    receipt = json.loads((HERE / "family-assignment-screen.json").read_text())
    nominations = receipt["colour_quadrupole_nominations"]
    nominees = nominations["identical_signed_changes_on_both_readers"]
    top = get_topology(topology_path, nominations["topology_digest"])
    core = np.flatnonzero(top.distance <= 2582)
    words = pinned_words(paths[0], receipt["words_sha256"], len(core), 1)
    clicks = [
        pinned_words(path, receipt["click_sweep_sha256"][str(date)], len(core), 2)
        for path, date in zip(paths[1:], (1, 1000), strict=True)
    ]
    axes = law.port_vectors()[0]

    def active(node):
        out = []
        for slot, peer in enumerate(top.neighbors[node]):
            back = int(top.reverse_slots[node, slot])
            p, q = int(top.ports[node, slot]), int(top.ports[peer, back])
            if np.any(axes[p] + axes[q]):
                out.append((slot, p, int(peer), back, q))
            else:
                for k in range(9):
                    np.testing.assert_allclose(sim.rotation(p, q, k), np.eye(6), atol=1e-14)
        return out

    handoffs = np.zeros((2, 2), int)
    matching = np.zeros((2, 2), int)
    select_clear = []
    for source_row in nominees:
        source_node = core[source_row]
        ((_, source_port, dest_node, _, dest_port),) = active(source_node)
        dest_row = int(np.searchsorted(core, dest_node))
        assert dest_row < len(core) and core[dest_row] == dest_node
        sectors = ((int(words[source_row]) >> source_port) & 1, (int(words[dest_row]) >> dest_port) & 1)
        handoffs[sectors] += 1
        changes = [
            ((clicks[1][i] >> port) & 1).astype(int) - ((clicks[0][i] >> port) & 1)
            for i, port in ((source_row, source_port), (dest_row, dest_port))
        ]
        combined = np.concatenate(changes)
        if combined[0] and np.all(combined == combined[0]):
            matching[sectors] += 1
            if sectors == (0, 0):
                select_clear.append(source_row)
    row = select_clear[0] if first_clear else nominees[0]
    node = core[row]
    ((slot, p, peer, back, q),) = active(node)
    assert active(peer) == [(back, q, node, slot, p)]
    peer_row = int(np.searchsorted(core, peer))
    assert core[peer_row] == peer
    rows = np.array([row, peer_row])
    nodes = [node, peer]
    base = int(top.meta["address_base"])
    addresses = tuple(base + int(top.address_suffixes[i].view(">u4").item()) for i in nodes)
    lower = int(np.argmin(nodes))
    pair = (q, p) if lower else (p, q)
    low_slot = back if lower else slot
    np.testing.assert_array_equal(sim.source_words(202, addresses, "native"), words[rows])
    tags = ((words[rows, None] >> np.arange(12)) & 1).astype(int)
    sector = int(tags[0, p])
    assert sector == tags[1, q]
    stocks = np.zeros((2, 12, 3))
    stocks[:, :, 0] = 1
    draw = sim.wide_draws(202)
    bits = 1 << np.arange(12)
    internal = np.array([[sim.rotation(*edge, k).real for k in range(9)] for edge in law.LABELLING])
    start = 3 * sector
    gateway = np.array(
        [sim.rotation(*pair, k).real[start : start + 3, start : start + 3] for k in range(9)]
    )
    dates = []
    for t in range(1000):
        order = range(30) if t % 2 == 0 else range(29, -1, -1)
        for seam in order:
            a, b = law.LABELLING[seam]
            same = tags[:, a] == tags[:, b]
            overlap = same * np.einsum("ij,ij->i", stocks[:, a], stocks[:, b])
            offered = draw(t, sim.INTERNAL, seam, addresses, 8)
            counts = (offered < np.clip((1 - overlap**2) / 2, 0, 1)[:, None]).sum(axis=1)
            for owner in range(2):
                for site in (a, b):
                    start = 3 * tags[owner, site]
                    stocks[owner, site] = (
                        internal[seam, counts[owner], start : start + 3, start : start + 3]
                        @ stocks[owner, site]
                    )
        left, right = stocks[0, p].copy(), stocks[1, q].copy()
        minus = float(np.clip((1 - (left @ right) ** 2) / 2, 0, 1))
        u = draw(t, sim.EXTERNAL, low_slot, (addresses[lower],), 8)[0]
        n = np.count_nonzero(u < minus)
        stocks[0, p], stocks[1, q] = gateway[n] @ left, gateway[n] @ right
        uniforms = draw(t, sim.READER, 0, addresses, 24).reshape(2, 2, 12)
        observed = (uniforms < (1 - stocks[:, None, :, 0] ** 2)) @ bits
        if t in (0, 999):
            np.testing.assert_array_equal(observed, clicks[int(t == 999)][rows])
        if t + 1 in (1, 2, 48, 500, 999, 1000):
            # Rebook the same native detector with only the incoming source
            # polarization changed to parallel or orthogonal to the actual peer.
            # Average over eight native signs; the single parked contact is fixed.
            rates = 1 - (gateway @ right)[:, 0] ** 2
            # At the archived post the native product channel applies the
            # same booked local rotation to each stock. Sum out the donor
            # in the two-stock terminal instrument. Opposite preparations
            # predict the same peer read when that bank is frozen.
            perpendicular = np.cross(right, np.eye(3)[np.argmin(abs(right))])
            perpendicular /= np.linalg.norm(perpendicular)
            peer_effect = np.kron(np.eye(3), np.diag([0.0, 1.0, 1.0]))
            for launch in (right, perpendicular):
                arrived = np.kron(gateway[n], gateway[n]) @ np.kron(launch, right)
                np.testing.assert_allclose(arrived @ peer_effect @ arrived, rates[n], atol=2e-12)

            def receipt_rate(probability):
                return sum(
                    comb(8, k) * probability**k * (1 - probability) ** (8 - k) * rates[k]
                    for k in range(9)
                )

            dates.append(
                {
                    "sweep": t + 1,
                    "original_count_replayed": int(n),
                    "reader_words": observed.tolist(),
                    "native_unconditional_receiver_probability": round(receipt_rate(minus), 9),
                    "aligned_source_or_parked_turn": round(receipt_rate(0), 9),
                    "orthogonal_source_receiver_probability": round(receipt_rate(0.5), 9),
                    "frozen_original_bank_receiver_probability_either_launch": round(float(rates[n]), 9),
                }
            )
    return {
        "source_row_port": [int(row), p],
        "peer_row_port": [peer_row, q],
        "sectors": [sector, sector],
        "launch_basis": "Source linear polarization parallel or orthogonal to the same incoming peer ray",
        "rebooked_source_arms": "Fresh eight-sign SWAP bank on the registered zero-charge product service",
        "nominee_bridges_by_source_peer_sector": handoffs.tolist(),
        "same_nonzero_change_all_four_readers_by_source_peer_sector": matching.tolist(),
        "archived_reader_bits_verified": 96,
        "dates": dates,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--files", required=True, nargs=3, type=Path, metavar=("WORDS", "CLICKS_1", "CLICKS_1000")
    )
    parser.add_argument("--topology", required=True, type=Path)
    parser.add_argument(
        "--first-clear",
        action="store_true",
        help="select the first clear-to-clear bridge with matching nonzero change on four readers",
    )
    args = parser.parse_args()
    print(json.dumps(run(args.files, args.topology, args.first_clear), indent=2))
