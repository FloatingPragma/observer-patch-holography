"""Compare collective booked pulses and pre-settlement balanced load sources in v2.

Run from RER with --output FILE. Optionally supply the deposited --table tables.bin.
All 480 primary source seams on the registered 320-observer pilot are included.
"""
import argparse
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from model.candidate_laws.reciprocal_seam_history.experiments.phase_arrival.replay import graph_distances


def different(left, right, columns):
    return np.any(left[:, columns] != right[:, columns], axis=1)


def count(mask):
    return int(np.count_nonzero(mask))


def booked_patch(runner, distances):
    baseline = runner.untreated
    candidates = np.flatnonzero((baseline[:, 22] == 1) & (baseline[:, 2] == 1))
    # Assign port IDs by native distance and address alone, before reading any outcome.
    sources = sorted(map(int, candidates), key=lambda i: (distances[0, i], i))[:12]
    if len(sources) != 12:
        raise ValueError("The compact source cannot book all twelve distinct port directions")
    # On a Choi held reference the registered analyzer 33-44 compares weak components.
    from model.experiments.joined_seam.current_epoch import probe_blades
    blade = [name for name, _ in probe_blades()].index("33-44")
    near = distances[sources].min(axis=0)
    peers = runner.graph[sources, baseline[sources, 23]]
    peer_mask = np.isin(np.arange(len(baseline)), peers)
    source_mask = near == 0
    reports = {}
    for family in ("stock", "collar"):
        readings = []
        for reverse in (0, 1):
            if family == "stock":
                changes = {owner: (-1, 1 + 2 * port + reverse, blade, -1)
                           for port, owner in enumerate(sources)}
            else:
                changes = {owner: (-1, -1, -1, reverse) for owner in sources}
            readings.append(runner.run(changes))
        positive, negative = readings
        row_change = different(positive, negative, slice(None))
        reports[family] = {
            "source_gauge_detectors_changed": count(source_mask & different(positive, negative, slice(31, 33))),
            "source_collar_reunion_changed": count(source_mask & (((positive[:, 44] ^ negative[:, 44]) & 4) != 0)),
            "booked_neighbour_copy_changed": count(peer_mask & different(positive, negative, slice(37, 40))),
            "changed_records_off_sources_and_booked_neighbours": count(row_change & ~source_mask & ~peer_mask),
            "remote_comparisons_by_distance": [
                {"distance": int(d), "receivers": count(near == d),
                 "changed_records": count(row_change & (near == d))}
                for d in np.unique(near) if d > 0
            ],
        }
    return {
        "source_selection": "The twelve admitted held-stock owners closest to native address 0, breaking ties by address, each book a distinct port. The holdings share no detector stock or coherent recombination.",
        "source_addresses_in_port_order": sources, "source_radius_from_address_zero": int(max(distances[0, sources])),
        "booked_receivers": peers.tolist(),
        "stock_contrast": "Simultaneously reverse each booked single pulse at fixed 33-44 analyzer. Each sign has its registered exposure.",
        "collar_contrast": "At the same twelve owners reverse the admitted collar sign, leaving all stock and clock settings untouched.",
        "arms": reports,
        "finite_scope": "Each terminal booking samples only its own local settings. The acquire pass then writes the original comparison copy at its booked peer and, for a formed pair, the passive partner half. No later probe uses either write. Hence a simultaneous change of any such settings can affect only the union of these supports. Distributed pulses are not a joint electromagnetic rotation.",
    }


def balanced_seams(runner, distances):
    graph = runner.graph
    edges = [(i, int(j)) for i, peers in enumerate(graph) for j in peers if i < j]
    tally = {}
    seams_with_distant_receipt = 0
    examples = []
    furthest_receipt = -1
    for a, b in edges:
        positive = runner.run({a: (2, -1, -1, -1), b: (0, -1, -1, -1)})
        negative = runner.run({a: (0, -1, -1, -1), b: (2, -1, -1, -1)})
        near = np.minimum(distances[a], distances[b])
        status = np.any((positive[:, 4:7] >> 4) != (negative[:, 4:7] >> 4), axis=1)
        acquisition = (positive[:, 22] == 1) ^ (negative[:, 22] == 1)
        common = (positive[:, 22] == 1) & (negative[:, 22] == 1)
        settings_match = ~different(positive, negative, slice(23, 31))
        held = common & settings_match & (positive[:, 2] == 1) & (negative[:, 2] == 1)
        formed = (common & settings_match & (positive[:, 2] == 2) & (negative[:, 2] == 2)
                  & (positive[:, 3] == negative[:, 3]) & (positive[:, 34] == negative[:, 34]))
        clock = common & settings_match & ~different(positive, negative, slice(40, 44))
        if status.any():
            largest = int(near[status].max())
            if largest >= 2:
                seams_with_distant_receipt += 1
            if largest > furthest_receipt:
                furthest_receipt = largest
                example_owner = int(np.flatnonzero(status & (near == largest))[0])
                examples = [{"source": [a, b], "receiver": example_owner, "distance": largest,
                             "positive_primary_status": (positive[example_owner, 4:7] >> 4).tolist(),
                             "negative_primary_status": (negative[example_owner, 4:7] >> 4).tolist()}]
        measures = {
            "comparisons": np.ones(len(graph), dtype=bool),
            "changed_any_row": different(positive, negative, slice(None)),
            "changed_public_primary_status": status, "changed_terminal_admission": acquisition,
            "changed_reconstructed_primary_load": np.any(
                (positive[:, 4:7] & 15) != (negative[:, 4:7] & 15), axis=1),
            "changed_incoming_terminal_copy": different(positive, negative, slice(37, 40)),
            "changed_passive_pair_readout_or_axis": different(positive, negative, slice(45, 47)),
            "matched_held_code_receivers": held,
            "changed_matched_held_detector": held & different(positive, negative, slice(31, 33)),
            "matched_formed_pair_receivers": formed,
            "changed_matched_formed_detector": formed & different(positive, negative, slice(35, 37)),
            "matched_hand_receivers": clock, "changed_matched_hand_clicks": clock & (positive[:, 33] != negative[:, 33]),
        }
        for name, mask in measures.items():
            if name not in tally:
                tally[name] = np.zeros(distances.max() + 1, dtype=int)
            tally[name] += np.bincount(near[mask], minlength=len(tally[name]))
    return {
        "seams": len(edges), "source": "Exchange a sealed double and vacancy across every undirected seam, retaining enrolments, ballots and every comparison draw. Equal combined occupation in both arms. Electrical neutrality of this load preparation is uncalibrated.",
        "public_primary_status": "The public strict/quiet/abstain write on each gateway. Earlier and later offers at one home can compete for its original double or vacancy.",
        "matched_comparison": "Both arms admit the same terminal route, chart, trial and detector. Held sources retain their original code stock; formed pairs also retain the same actual partner and analyzer. Hand comparisons have equal exposure.",
        "seams_changing_public_primary_status_at_distance_2_or_more": seams_with_distant_receipt,
        "furthest_changed_public_primary_status": furthest_receipt, "example_at_furthest_distance": examples,
        "census_by_distance": [{"distance": d, **{name: int(values[d]) for name, values in tally.items()}}
                               for d, comparisons in enumerate(tally["comparisons"]) if comparisons],
        "clock_scope": "The three primary records carry booking dependency depths. The four hand clicks time the separate terminal comparison at its prescribed exposure. No native clock reads a first arrival of the intervened source.",
        "detector_scope": "With matched terminal settings, held probabilities depend only on chart, trial and blade. Formed correlations add two analyzer axes. Hand probabilities depend only on exposure. For a fixed address and common draws, these matched outcomes therefore agree under any primary loading contrast; terminal admission and public primary receipts can still change.",
    }


def experiment(scratch, table):
    runner = NativePreparation(scratch, table)
    distances = np.array([graph_distances(runner.graph, src) for src in range(len(runner.graph))])
    return {"release": "20261201-coupled-v2", "level": 2, "owners": len(runner.graph),
            "seed": runner.seed, "kernel_sha256": runner.kernel_hash, "table_sha256": TABLE_HASH,
            "untreated_sha256": runner.untreated_hash, "terminal_patch": booked_patch(runner, distances),
            "sealed_balanced_load": balanced_seams(runner, distances),
            "photon_scope": "A candidate signal must reach independently clocked receivers and reproduce the previously calibrated electromagnetic response on the same source. The v2 primary status census and booked terminal copies record different comparisons; neither protocol measures that joint observable."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path, help="Production tables.bin; regenerated if omitted")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="oph-collective-release-") as folder:
        scratch = Path(folder)
        result = experiment(scratch, args.table or build_table(scratch))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
