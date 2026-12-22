"""Compare native optical receiver histories across the donor's incident bookings."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .....row_22.lean_10m_evidence.colour_identity_readout import rotation_bank
from .. import photon_routes_held as held
from .. import photon_routes_replay as routes
from ..closed_return.__main__ import ARCHIVE, enroll
from ..vertex_or_transient.__main__ import verify


OUT = Path(__file__).with_name("receipt.json")
ARMS = ("ordinary", "parked", "fixed_active_word", "fixed_three_words")
POPCOUNT = np.array([n.bit_count() for n in range(256)])
POWERS = 1 << np.arange(12)
VISITS = np.sqrt(np.arange(5) / 2 * (4 + np.arange(5) / 2) / 12)


def bytes_from(probabilities, draws):
    return np.packbits(draws < probabilities[..., None], axis=-1, bitorder="little")[..., 0]


def signs(left, right, same_sector):
    overlap = np.sum(left * right, axis=-1) * same_sector
    return np.clip((1 - overlap**2) / 2, 0, 1)


def step(rays, sweep, park, inside, links, gateways, draws, tags, clock_ports, donor, frontier):
    local_draws, edge_draws, terminal_draws = draws
    active, *passive = frontier
    donor_port = links[active][4]
    parked_seam = max(i for i, edge in enumerate(law.LABELLING) if donor_port in edge)
    local = np.empty(rays.shape[:2] + (30,), dtype=np.uint8)
    ticks = np.zeros(rays.shape[:2])
    for index in range(30) if sweep % 2 == 0 else reversed(range(30)):
        p, q = law.LABELLING[index]
        chance = signs(rays[:, :, p], rays[:, :, q], tags[:, p] == tags[:, q])
        local[:, :, index] = bytes_from(chance, local_draws[index])
        counts = POPCOUNT[local[:, :, index]]
        at_clock = (clock_ports == p) | (clock_ports == q)
        ticks[:, at_clock] += VISITS[np.minimum(counts[:, at_clock], 4)]
        for port in (p, q):
            turned = (inside[index, counts, tags[:, port]] @ rays[:, :, port, :, None])[..., 0]
            if park and index == parked_seam and port == donor_port:
                turned[1:, donor] = rays[1:, donor, port]
            rays[:, :, port] = turned

    proposed = np.empty((len(rays), len(links)), dtype=np.uint8)
    posted = proposed.copy()
    comparison = np.empty(proposed.shape)
    for i, (a, b, _, _, p, q, mobile) in enumerate(links):
        comparison[:, i] = signs(rays[:, a, p], rays[:, b, q], tags[a, p] == tags[b, q])
        proposed[:, i] = bytes_from(comparison[:, i], edge_draws[i])
        word = proposed[:, i].copy()
        if len(rays) > 1:
            if i == active:
                word[2:] = word[0]
            elif i in passive:
                word[3] = word[0]
        posted[:, i] = word
        if mobile:
            counts = POPCOUNT[word]
            for owner, port in ((a, p), (b, q)):
                rays[:, owner, port] = (gateways[i, counts, tags[owner, port]] @
                                        rays[:, owner, port, :, None])[..., 0]
    probability = np.clip(1 - rays[:, :, :, 0] ** 2, 0, 1)
    hits = (terminal_draws < probability[:, :, None, :]) @ POWERS
    return local, proposed, posted, comparison, hits, probability, ticks


def run():
    topology, source, _, _, _, _ = enroll()
    owners = topology["enrolled_owners"]
    links = topology["enrolled_links"]
    rows = [o["row"] for o in owners]
    donor, receiver = (rows.index(row) for row in (7961444, 7961449))
    frontier = [i for i, edge in enumerate(links) if donor in edge[:2]]
    active, *passive = frontier
    assert links[active][:2] == [donor, receiver] and links[active][4:7] == [8, 10, True]
    assert len(passive) == 2 and all(not links[i][-1] for i in passive)
    outside = [i for i in range(len(owners)) if i != donor]
    other_links = [i for i in range(len(links)) if i not in passive]
    addresses = tuple(int(o["address"]) for o in owners)
    tags = (np.array([o["sector_word"] for o in owners])[:, None] >> np.arange(12)) & 1
    clock_ports = np.asarray([o["internal_clock_port"] for o in owners])
    for i in frontier:
        a, b, _, _, p, q, _ = links[i]
        assert tags[a, p] == tags[b, q] == 0
    archive = routes.baseline_words(source, owners)
    design = json.loads(held.DESIGN.read_text())
    reference = json.loads(held.RECEIPT.read_text())
    assert sha256(held.DESIGN.read_bytes()).hexdigest() == reference["design_sha256"]
    assert sha256(routes.SOURCE.read_bytes()).hexdigest() == design["source"]["archived_ranges_sha256"]
    starts = [s - 1 for s in design["held_parked_sweeps"]]
    assert len(starts) == 16
    inside = np.array([rotation_bank(*edge) for edge in law.LABELLING])
    gateways = np.array([rotation_bank(edge[4], edge[5]) for edge in links])
    for i, edge in enumerate(links):
        if not edge[-1]:
            np.testing.assert_allclose(gateways[i], np.broadcast_to(np.eye(3), gateways[i].shape), atol=1e-13)
    for _, _, p, q in topology["exterior_identity_gateways"]:
        turn = rotation_bank(p, q)
        np.testing.assert_allclose(turn, np.broadcast_to(np.eye(3), turn.shape), atol=1e-13)
    draw = sim.wide_draws(202)
    rays = np.zeros((1, len(rows), 12, 3))
    rays[..., 0] = 1
    windows = []
    for sweep in range(1000):
        if sweep in starts:
            rays = np.repeat(rays[:1], len(ARMS), axis=0)
            window = {"start": sweep + 1, "bookings": []}
            elapsed = np.zeros((len(ARMS), len(rows)))
            windows.append(window)
        draws = (
            [draw(sweep, sim.INTERNAL, j, addresses, 8) for j in range(30)],
            np.asarray([draw(sweep, sim.EXTERNAL, ls, (addresses[a],), 8)[0]
                        for a, _, ls, _, _, _, _ in links]),
            draw(sweep, sim.READER, 0, addresses, 24).reshape(len(rows), 2, 12),
        )
        local, proposed, posted, chances, hits, probabilities, tick = step(
            rays, sweep, sweep in starts, inside, links, gateways, draws, tags, clock_ports, donor, frontier,
        )
        if sweep + 1 in archive:
            bank, terminals = archive[sweep + 1]
            np.testing.assert_array_equal(local[0], bank[:, :30])
            np.testing.assert_array_equal(hits[0], terminals)
            for j, (a, b, left, right, *_) in enumerate(links):
                assert bank[a, 30 + left] == posted[0, j] == bank[b, 30 + right]
        if len(rays) == 1:
            continue

        elapsed += tick
        np.testing.assert_array_equal(posted[2, other_links], posted[0, other_links])
        np.testing.assert_array_equal(posted[3], posted[0])
        for signal in (local, hits, probabilities, elapsed):
            np.testing.assert_array_equal(signal[2, outside], signal[0, outside])
            np.testing.assert_array_equal(signal[3, outside], signal[0, outside])
        # Exact meter inputs also fix the output law of a separate local read.
        np.testing.assert_array_equal(rays[2, outside], rays[0, outside])
        np.testing.assert_array_equal(rays[3, outside], rays[0, outside])
        if sweep in starts:
            assert not np.array_equal(rays[3, donor, 8], rays[0, donor, 8])
        window["bookings"].append({
            "sweep": sweep + 1,
            "posted_words_by_arm": posted.tolist(),
            "offered_frontier_words_by_arm": proposed[:, frontier].tolist(),
            "two_owner_terminal_words_by_arm": hits[:, (donor, receiver)].tolist(),
            "two_owner_elapsed_visits_by_arm": np.round(elapsed[:, (donor, receiver)], 10).tolist(),
            "passive_sign_contrasts_at_fixed_active_word": np.round(chances[2, passive] - chances[0, passive], 12).tolist(),
            "donor_and_receiver_terminal_probability_max_change_by_arm": np.round(
                abs(probabilities[1:, (donor, receiver)] - probabilities[0, (donor, receiver)]).max(axis=2), 12
            ).tolist(),
        })
        if len(window["bookings"]) == routes.LAGS:
            rays = rays[:1].copy()

    appointments = [entry for window in windows for entry in window["bookings"]]
    words = np.array([entry["posted_words_by_arm"] for entry in appointments])
    assert len(appointments) == 320
    changed = POPCOUNT[words[:, 1:] ^ words[:, :1]]
    receiver_ends = [i for i, edge in enumerate(links) if receiver in edge[:2] and i != active]
    assert len(receiver_ends) == 2
    by_window = changed.reshape(len(starts), routes.LAGS, 3, -1)
    for reading in reference["witness_results"]:
        row = reading["reader"]
        edge, = [i for i in (*passive, *receiver_ends) if row in (rows[j] for j in links[i][:2])]
        assert by_window[:, :, 0, edge].sum(axis=1).tolist() == reading["changed_sign_bits_by_start"]
    assert changed[:, 0, receiver_ends].any()
    assert np.all(changed[:, 1, passive].sum(axis=0) > 0)
    flows = np.array([entry["donor_and_receiver_terminal_probability_max_change_by_arm"] for entry in appointments])
    assert flows[:, 0, 1].max() > 0
    return {
        "archive_source_sha256": sha256(routes.SOURCE.read_bytes()).hexdigest(),
        "archive_extension_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
        "held_design_sha256": sha256(held.DESIGN.read_bytes()).hexdigest(),
        "held_route_receipt_sha256": sha256(held.RECEIPT.read_bytes()).hexdigest(),
        "archive_sweeps": sorted(archive),
        "compared_original_sign_bits": len(archive) * (len(rows) * 30 + len(links)) * 8,
        "compared_original_terminal_bits": len(archive) * len(rows) * 24,
        "owner_rows": rows,
        "row_and_port_pairs_by_link": [[[rows[a], p], [rows[b], q]] for a, b, _, _, p, q, _ in links],
        "parked_source_donor_and_receiver": [rows[donor], rows[receiver]],
        "frontier_link_indices": frontier,
        "other_receiver_link_indices": receiver_ends,
        "arm_order": list(ARMS),
        "appointments": len(appointments),
        "changed_posted_bits_per_link_by_control": changed.sum(axis=0).tolist(),
        "appointments_with_changed_words_per_link_by_control": (changed > 0).sum(axis=0).tolist(),
        "windows_with_changed_words_per_link_by_control": (by_window > 0).any(axis=1).sum(axis=0).tolist(),
        "outside_terminal_bits_checked_against_ordinary_in_each_fixed_arm": len(appointments) * len(outside) * 24,
        "outside_internal_sign_bits_checked_against_ordinary_in_each_fixed_arm": len(appointments) * len(outside) * 30 * 8,
        "maximum_terminal_probability_change_by_control_and_measured_owner": flows.max(axis=0).tolist(),
        "maximum_passive_comparison_contrasts_at_fixed_active_word": abs(
            np.array([entry["passive_sign_contrasts_at_fixed_active_word"] for entry in appointments])
        ).max(axis=0).tolist(),
        "windows": windows,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        OUT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(OUT.read_text()), result)
    print("Changed bits by link in the parked, active-word and three-word controls:",
          result["changed_posted_bits_per_link_by_control"])
