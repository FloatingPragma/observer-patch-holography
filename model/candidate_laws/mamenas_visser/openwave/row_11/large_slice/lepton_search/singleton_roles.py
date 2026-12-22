"""Test three anonymous one-port source tags against native singleton contact records."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import permutations
import gzip
import json
from math import comb, log, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_22.archive_colour_families import (
    measure as excerpt,
)
from model.experiments.mamenas_visser_formation import dynamic_slice as sim
from .shortlist_held_arrivals import get_topology

HERE = Path(__file__).resolve().parent
DRAW = sim.wide_draws(202)
SHOTS = 262144


def first_internal(owners):
    """Replay all 30 first-sweep bookings before any inter-owner comparison."""
    words = sim.source_words(202, owners, "native")
    sectors = words[:, None] >> np.arange(12) & 1
    frames = np.tile(np.eye(3), (len(owners), 12, 1, 1))
    banks = np.empty((len(owners), 30), dtype=np.uint8)
    for seam, (p, q) in enumerate(law.LABELLING):
        left, right = frames[:, p, :, 0], frames[:, q, :, 0]
        overlap = np.sum(left * right, axis=1) * (sectors[:, p] == sectors[:, q])
        signs = DRAW(0, sim.INTERNAL, seam, owners, 8) < ((1 - overlap**2) / 2)[:, None]
        banks[:, seam] = np.packbits(signs, axis=1, bitorder="little")[:, 0]
        count = signs.sum(axis=1)
        for port in (p, q):
            for sector in (0, 1):
                for n in range(1, 9):
                    take = (count == n) & (sectors[:, port] == sector)
                    if np.any(take):
                        start = 3 * sector
                        block = sim.rotation(p, q, n)[
                            start : start + 3, start : start + 3
                        ]
                        if np.any(block.imag):
                            raise ValueError(
                                "First-sweep stock rotation left the real orbital frame"
                            )
                        frames[take, port] = block.real @ frames[take, port]
    return words, banks, frames


def endpoint_probabilities(ports, frame, receiver, sign):
    """Integrate native eight-shot booking, then read donor tags and the ordinary peer click."""
    peer_click = np.zeros(3)
    terminal = np.zeros((3, 3))
    peer_click_joint = np.zeros((3, 3))
    for n in range(9):
        weight = comb(8, n) * sign**n * (1 - sign) ** (8 - n)
        block = sim.rotation(*ports, n)[3:, 3:]
        clicked = np.clip(1 - abs((block @ receiver)[0]) ** 2, 0, 1)
        by_tag = weight[None, :] * abs(block @ frame) ** 2
        peer_click += weight * clicked
        terminal += by_tag
        peer_click_joint += by_tag * clicked
    np.testing.assert_allclose(terminal.sum(axis=0), np.ones(3), atol=1e-13)
    return np.clip(peer_click, 0, 1), terminal, peer_click_joint


def direction(table):
    excess = table - table.T
    return max(
        (min(excess[u, v], excess[u, w], excess[v, w]), (u, v, w))
        for u, v, w in permutations(range(3))
    )


def report(probe, shots=SHOTS, shuffle_test=False):
    a, p, b, q, sign, remote, table, joint, geometry, rows, collectors = probe
    margin, ranks = direction(table)
    joint_margin, joint_ranks = direction(joint)
    shuffled = table * remote[None, :]
    shuffled_margin, shuffled_ranks = direction(shuffled)
    pair = (p, q) if a < b else (q, p)
    leakage = max(np.max(abs(sim.rotation(*pair, n)[:3, 3:])) for n in range(9))
    if leakage > 1e-14:
        raise ValueError("Gateway booked turn mixes protected sectors")
    stations = []
    for seed in (520202, 520203):
        rng = np.random.default_rng(seed)
        banks = np.array(
            [
                rng.multinomial(shots, probs)
                for probs in np.concatenate((joint, table - joint)).T
            ]
        ).T
        stations.append(banks.tolist())
    # Four probabilities per input (three joint cells plus a remote marginal
    # per input), two stations and four candidates; reserve another 24
    # for the selected independent-marginal control.
    radius = sqrt(log(2 * 120 / 0.01) / (2 * shots))
    remote_separated = []
    directed = []
    for counts in stations:
        arrived = np.array(counts[:3]) / shots
        remote_separated.append(min(np.diff(np.sort(arrived.sum(axis=0)))) > 2 * radius)
        u, v, w = joint_ranks
        flux = arrived - arrived.T
        directed.append(min(flux[u, v], flux[u, w], flux[v, w]) > 2 * radius)
    shuffled_lower_bounds = []
    if shuffle_test:
        for seed in (520204, 520205):
            rng = np.random.default_rng(seed)
            joint_counts = (
                np.array(
                    [
                        rng.multinomial(shots, probs)[:3]
                        for probs in np.concatenate((shuffled, table - shuffled)).T
                    ]
                ).T
                / shots
            )
            u, v, w = shuffled_ranks
            flux = joint_counts - joint_counts.T
            shuffled_lower_bounds.append(
                float(min(flux[u, v], flux[u, w], flux[v, w]) - 2 * radius)
            )
    return {
        "owner": str(a),
        "marked_port": p,
        "peer": str(b),
        "peer_port": q,
        "reported_rows": rows,
        "other_clear_gateway_receivers": collectors,
        "marked_to_clear_amplitude_all_nine_gateway_settings": float(leakage),
        "within_input_shuffled_joint_order": list(shuffled_ranks) if shuffled_margin > 1e-10 else None,
        "within_input_shuffled_minimum_excess": float(shuffled_margin),
        "geometry": geometry,
        "shared_sign_probabilities": sign.tolist(),
        "ordinary_peer_click_probabilities": remote.tolist(),
        "fresh_diagnostic_joint_counts": stations,
        "shots_per_tag_per_station": shots,
        "shuffled_reader_minimum_direction_lower_bounds": shuffled_lower_bounds,
        "simultaneous_99pct_radius": radius,
        "three_remote_rates_resolved_at_both_stations": all(remote_separated),
        "same_arrival_directions_resolved_at_both_stations": bool(joint_margin > 1e-10 and all(directed)),
        "same_arrival_joint_probabilities": joint.tolist(),
        "same_arrival_terminal_to_outgoing": list(joint_ranks) if joint_margin > 1e-10 else None,
        "same_arrival_minimum_excess": float(joint_margin),
        "local_terminal_probabilities": table.tolist(),
        "order_terminal_to_most_outgoing": list(ranks) if margin > 1e-10 else None,
        "minimum_directional_excess": float(margin),
    }


def run(topology_path, clicks_path):
    accession = json.loads(excerpt.RUN.read_bytes())
    retained = json.loads(gzip.decompress(excerpt.RECEIPT.read_bytes()))
    excerpts, source = retained["excerpts"], retained["source"]
    excerpt.verify_excerpt(excerpts, accession["archive"], source)
    enrollment = json.loads((HERE / "archive-enrollment.json").read_bytes())
    donors = json.loads(gzip.decompress((HERE / "archive-donors.json.gz").read_bytes()))
    if (
        source["topology_digest"] != enrollment["topology_digest"]
        or source["word_sha256"] != enrollment["initial_words_sha256"]
        or source["uri"] != enrollment["archive"]
    ):
        raise ValueError("Donor and centre tables identify different inputs")

    census = Counter()
    candidates = []
    isolated = set()
    for donor in donors:
        gate = donor["marked_gateway"]
        if gate is None or gate["receiver_clear"]:
            isolated.add(donor["owner"])
            census["isolated"] += 1
            census["isolated_held_two_station_confirmed"] += donor[
                "mark_passes_both_panels"
            ]
        elif gate["receiver_in_reported_core"]:
            candidates.append(donor)
        else:
            census["peer_word_outside_reported_core"] += 1
    if len(donors) != enrollment["tally"]["singleton_donors"]:
        raise ValueError("Incomplete singleton inventory")
    if any(d["owner"] not in isolated for d in enrollment["shortlist"]):
        raise ValueError(
            "An enrolled opposite-sector singleton has a like-sector neighbor"
        )

    centre = excerpts[0]
    singleton = next(d for d in donors if d["owner"] == centre["owner"])
    port = singleton["marked_port"]
    if centre["owner"] not in isolated or centre["sector_word"] != (1 << port):
        raise ValueError("Joined centre is not an isolated singleton")
    stop_rows = {}
    for stop, (frames, _) in excerpt.replay_owner(centre).items():
        prob = np.abs(frames[port]) ** 2
        cycle = [
            prob[(tag + 1) % 3, tag] - prob[tag, (tag + 1) % 3] for tag in range(3)
        ]
        np.testing.assert_allclose(cycle, [cycle[0]] * 3, atol=1e-12)
        np.testing.assert_allclose(prob.sum(axis=0), np.ones(3), atol=1e-12)
        np.testing.assert_allclose(prob.sum(axis=1), np.ones(3), atol=1e-12)
        stop_rows[stop] = {"forward_minus_reverse_cycle": cycle}

    owners = sorted(
        {int(e["owner"]) for e in excerpts}
        | {int(d["owner"]) for d in candidates}
        | {int(d["marked_gateway"]["receiver"]) for d in candidates}
    )
    index = {owner: i for i, owner in enumerate(owners)}
    words, banks, frames = first_internal(owners)
    for e in excerpts:
        idx = index[int(e["owner"])]
        if words[idx] != e["sector_word"]:
            raise ValueError(
                "First-sweep source word disagrees with the archived excerpt"
            )
        np.testing.assert_array_equal(
            banks[idx], list(bytes.fromhex(e["banks_hex"])[:30])
        )

    top = get_topology(topology_path, source["topology_digest"])
    core = np.flatnonzero(top.distance <= accession["summary"]["radius"])
    suffixes = top.address_suffixes.view(">u4").ravel()
    base = int(top.meta["address_base"])
    nodes = np.searchsorted(
        suffixes, np.array([a - base for a in owners], dtype=np.uint32)
    )
    rows = np.searchsorted(core, nodes)
    np.testing.assert_array_equal(core[rows], nodes)
    if any(int(suffixes[n]) + base != a for a, n in zip(owners, nodes, strict=True)):
        raise ValueError("Address differs from the slice carrier")
    snapshots = json.loads((HERE.parent / "protected-shapes.json").read_bytes())
    payload = clicks_path.read_bytes()
    if sha256(payload).hexdigest() != snapshots["click_sweep_sha256"]["1"]:
        raise ValueError("First sweep differs from enrolled two-station readings")
    original_clicks = np.frombuffer(payload, dtype="<u2").reshape(len(core), 2)
    reader_draws = DRAW(0, sim.READER, 0, owners, 24).reshape(len(owners), 2, 12)

    # Enrol by the probability gaps in the shared sign bank only. Use the
    # separate ordinary remote terminal click as the held readout.
    best = {}
    best_joint = None
    best_controlled = None
    for donor in candidates:
        gate = donor["marked_gateway"]
        a, b = int(donor["owner"]), int(gate["receiver"])
        p, q = donor["marked_port"], gate["receiver_port"]
        if words[index[a]] != 1 << p or not (int(words[index[b]]) >> q & 1):
            raise ValueError(
                "Reconstructed source words disagree with registered donor/peer"
            )
        receiver = frames[index[b], q, :, 0]
        sign = np.clip((1 - (receiver @ frames[index[a], p]) ** 2) / 2, 0, 1)
        score = float(min(np.diff(np.sort(sign))))
        if score > 1e-10:
            census["first_gateway_distinguishes_three_inputs_in_expectation"] += 1
        pair = (p, q) if a < b else (q, p)
        ia, ib = index[a], index[b]
        lo, hi = (ia, ib) if a < b else (ib, ia)
        slot = np.flatnonzero(top.neighbors[nodes[lo]] == nodes[hi]).item()
        if (
            tuple(
                (
                    top.ports[nodes[lo], slot],
                    top.ports[nodes[hi], top.reverse_slots[nodes[lo], slot]],
                )
            )
            != pair
        ):
            raise ValueError("Native gateway chart disagrees with donor and peer")
        n = np.count_nonzero(DRAW(0, sim.EXTERNAL, slot, (owners[lo],), 8) < sign[0])
        native_block = sim.rotation(*pair, int(n))[3:, 3:]
        for ix, port_id in ((ia, p), (ib, q)):
            prob = 1 - abs((native_block @ frames[ix, port_id, :, 0])[0]) ** 2
            actual = original_clicks[rows[ix]] >> port_id & 1
            np.testing.assert_array_equal(actual, reader_draws[ix, :, port_id] < prob)
        remote, table, joint = endpoint_probabilities(
            pair, frames[ia, p], receiver, sign
        )
        if min(np.diff(np.sort(remote))) > 1e-10:
            census["ordinary_peer_distinguishes_three_inputs_in_expectation"] += 1
        margin, ranks = direction(table)
        joint_margin, joint_ranks = direction(joint)
        if margin > 1e-10:
            census["local_three_tag_directional_order_without_neutral_gate"] += 1
        peer_margin = float(min(np.diff(np.sort(remote))))
        if joint_margin > 1e-10 and peer_margin > 1e-10:
            census["peer_click_and_three_directed_same_arrival_tag_pairs"] += 1
        n_clear = len(donor["clear_gateway_receivers"])
        collectors = []
        for c in donor["clear_gateway_receivers"]:
            source_port, receiver_port = c["source_port"], c["receiver_port"]
            slot = np.flatnonzero(top.ports[nodes[ia]] == source_port).item()
            node = int(top.neighbors[nodes[ia], slot])
            row = int(np.searchsorted(core, node))
            if core[row] != node or int(suffixes[node]) + base != int(c["receiver"]):
                raise ValueError(
                    "Registered clear collector lies outside the reported core"
                )
            if (
                top.ports[node, top.reverse_slots[nodes[ia], slot]] != receiver_port
                or int(sim.source_words(202, (int(c["receiver"]),), "native")[0])
                >> receiver_port
                & 1
            ):
                raise ValueError(
                    "Deposited clear receiver disagrees with the formation draw or wiring"
                )
            collectors.append(
                {
                    "source_port": source_port,
                    "peer_row": row,
                    "peer_port": receiver_port,
                }
            )
        probe = (
            a,
            p,
            b,
            q,
            sign,
            remote,
            table,
            joint,
            gate["geometry"],
            [int(rows[ia]), int(rows[ib])],
            collectors,
        )
        key = (score, -a)
        if gate["geometry"] not in best or key > best[gate["geometry"]][0]:
            best[gate["geometry"]] = (key, probe)
        joint_key = (min(peer_margin, joint_margin), -a)
        if best_joint is None or joint_key > best_joint[0]:
            best_joint = (joint_key, probe)
        shuffled_margin, shuffled_ranks = direction(table * remote[None, :])
        if joint_margin > 1e-10 and peer_margin > 1e-10:
            if n_clear == 2:
                census["joint_candidates_with_two_extra_clear_receivers"] += 1
            if shuffled_margin > 1e-10 and shuffled_ranks == joint_ranks:
                census["joint_order_reproduced_by_within_input_shuffle"] += 1
            else:
                census["joint_order_changes_or_is_lost_on_shuffle"] += 1
                if n_clear == 2:
                    census[
                        "joint_order_changes_or_is_lost_on_shuffle_with_two_clear_receivers"
                    ] += 1
                    if best_controlled is None or joint_key > best_controlled[0]:
                        best_controlled = (joint_key, probe)
        if (
            n_clear == 2
            and peer_margin > 1e-10
            and joint_margin > 1e-10
            and shuffled_margin < -1e-10
        ):
            census["joint_order_lost_on_shuffling_with_two_extra_clear_receivers"] += 1
    # Every supported ordered port pair, including pairs unused by this cut.
    # A common random threshold at a cross-sector comparison sees exactly
    # one half for either within-mark launch. This audits the service premise
    # of FrontRecords.component_history for the complete clear readout.
    leakage = 0.0
    for p in range(12):
        for q in range(12):
            for n in range(9):
                turn = sim.rotation(p, q, n)
                leakage = max(
                    leakage, np.max(abs(turn[:3, 3:])), np.max(abs(turn[3:, :3]))
                )
    if leakage != 0:
        raise ValueError("An ordinary booking crosses the registered sector cut")
    for label in (
        "joint_order_changes_or_is_lost_on_shuffle_with_two_clear_receivers",
        "joint_order_lost_on_shuffling_with_two_extra_clear_receivers",
        "joint_order_changes_or_is_lost_on_shuffle",
    ):
        census.setdefault(label, 0)
    return {
        "core": enrollment["core_owners"],
        "ordered_port_pair_and_count_checks": 12 * 12 * 9,
        "maximum_cross_sector_amplitude": float(leakage),
        "singletons": len(donors),
        **dict(census),
        "marked_core_gateway": len(candidates),
        "isolated_shortlist": len(enrollment["shortlist"]),
        "centre_row": centre["reported_row"],
        "centre_replayed_two_station_bits": 24000,
        "centre_marked_port": port,
        "centre_counts_as_enrollment_confirmation": singleton[
            "mark_passes_both_panels"
        ],
        "centre_complete_tag_tables": stop_rows,
        "verified_first_internal_banks": 30 * len(excerpts),
        "verified_first_gateway_endpoint_bits": len(candidates) * 4,
        "first_sweep_click_sha256": snapshots["click_sweep_sha256"]["1"],
        "best_shared_sign_separation_by_geometry": {
            g: report(item[1]) for g, item in sorted(best.items())
        },
        "best_joint_same_arrival": report(best_joint[1]),
        "best_shuffling_control_with_two_clear_receivers": None
        if best_controlled is None
        else report(best_controlled[1], shots=2**33, shuffle_test=True),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("topology", type=Path)
    parser.add_argument("sweep_one_clicks", type=Path)
    args = parser.parse_args()
    print(json.dumps(run(args.topology, args.sweep_one_clicks), indent=2))
