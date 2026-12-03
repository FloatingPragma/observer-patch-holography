"""Pulse one enrolled material seam against a quiet, equal-load background.

Run from RER with python3 -B -m model.candidate_laws.reciprocal_seam_history.experiments.higgs_response.isolated_formation
and --output PATH. An optional --tables PATH reuses the checksum-verified acquisition table.
"""
import argparse
from pathlib import Path
from tempfile import TemporaryDirectory
import json

import numpy as np

from ....reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from ....reciprocal_seam_history.experiments.phase_arrival.replay import graph_distances


def measure(runner):
    graph = runner.graph
    owners = len(graph)
    # All homes singly occupied. Only the selected two endpoints ever change
    # their load; the same random offerings, clock and outcome draws are reused.
    quiet_inputs = {owner: (1, -1, -1, 0) for owner in range(owners)}
    quiet = runner.run(quiet_inputs)
    if np.any(quiet[:, 2] != 1):
        raise ValueError("A pair formed in the all-single reference")
    distances = np.asarray([graph_distances(graph, owner) for owner in range(owners)])
    admitted = refused = source_reads = uncopied = reunion_flips = phase_remote_changes = 0
    bands = ("one_gateway", "two_gateways", "three_or_more_gateways")
    totals = {band: {} for band in bands}
    for left, neighbours in enumerate(graph):
        for slot, right_id in enumerate(neighbours):
            right = int(right_id)
            if right <= left:
                continue
            inputs = quiet_inputs.copy()
            inputs[left], inputs[right] = (2, -1, -1, 0), (0, -1, -1, 0)
            pulse = runner.run(inputs)
            back = int(runner.reverse[left, slot])
            forward, reverse = int(pulse[left, 4 + slot]), int(pulse[right, 4 + back])
            if (forward & 15, reverse & 15) != (2, 8) or forward >> 4 != reverse >> 4:
                raise ValueError("Endpoints disagree about the input or the repair")
            if forward >> 4 == 3:
                refused += 1
                if np.any(pulse[:, 2] == 2):
                    raise ValueError("A pair formed on a refused launch")
                continue
            if (forward >> 4 != 1 or pulse[left, 3] != slot or pulse[right, 3] != back
                    or np.count_nonzero(pulse[:, 2] == 2) != 2):
                raise ValueError("The requested isolated formation was not recorded at both ends")
            admitted += 1

            # The collar phase is an independently booked local control.
            # Flip it only at the registered lower-address source of this pair.
            inputs[left] = (2, -1, -1, 1)
            flipped = runner.run(inputs)
            elsewhere = np.arange(owners) != left
            phase_remote_changes += int(np.any(flipped[elsewhere] != pulse[elsewhere], axis=1).sum())
            if pulse[left, 22] == 1:
                source_reads += 1
                if not (int(pulse[left, 44]) & 2):
                    uncopied += 1
                    reunion_flips += int((pulse[left, 44] ^ flipped[left, 44]) & 4 != 0)

            distance = np.minimum(distances[left], distances[right])
            acquired = (pulse[:, 22] == 1) & (quiet[:, 22] == 1)
            common = acquired & (distance > 0)
            if (np.any(pulse[common, 2] != 1)
                    or not np.array_equal(pulse[common, 23:31], quiet[common, 23:31])):
                raise ValueError("A spectator comparison changed its stock, route or analyzer")
            for name, within in zip(bands, (distance == 1, distance == 2, distance >= 3), strict=True):
                matched = common & within
                counts = {
                    "observer_rows": int(within.sum()),
                    "changed_primary_gateway_receipts": int(np.any(pulse[within, 4:7] != quiet[within, 4:7], axis=1).sum()),
                    "changed_terminal_status": int(np.count_nonzero(pulse[within, 22] != quiet[within, 22])),
                    "changed_incoming_comparison_copies": int(np.any(pulse[within, 37:40] != quiet[within, 37:40], axis=1).sum()),
                    "matched_held_observer_comparisons": int(matched.sum()),
                    "changed_own_held_outcomes": int(np.any(pulse[matched, 31:33] != quiet[matched, 31:33], axis=1).sum()),
                    "changed_own_clock_clicks": int(np.count_nonzero(pulse[matched, 33] != quiet[matched, 33])),
                    "changed_own_clock_exposures": int(np.any(pulse[matched, 40:44] != quiet[matched, 40:44], axis=1).sum()),
                }
                for key, count in counts.items():
                    totals[name][key] = totals[name].get(key, 0) + count
    if admitted + refused != 3 * owners // 2:
        raise ValueError("Incomplete native seam census")
    return {
        "owners": owners, "seed": runner.seed, "untreated_rows_sha256": runner.untreated_hash,
        "kernel_sha256": runner.kernel_hash, "enrolled_and_formed": admitted,
        "launch_refused": refused, "formed_sources_with_terminal_read": source_reads,
        "uncopied_local_collar_reads": uncopied, "flipped_uncopied_local_reunions": reunion_flips,
        "other_observer_rows_changed_by_phase_flip": phase_remote_changes,
        "formation_vs_quiet_outside_source": totals,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="reciprocal-isolated-formation-") as directory:
        scratch = Path(directory)
        table = args.tables or build_table(scratch)
        experiments = []
        for level in (1, 2):
            folder = scratch / str(level)
            folder.mkdir()
            experiments.append(measure(NativePreparation(folder, table, level=level)))
    result = {
        "release": "20261201-coupled-v2", "tables_sha256": TABLE_HASH,
        "preparation": "Scan every undirected seam once. All homes begin singly occupied except the lower endpoint (double) and upper endpoint (vacant). Compare with two singles at fixed total load, ballots, port settings and detector draws. Pair both with the same positive collar control. A third preparation flips the lower endpoint's independent collar phase after a successful primary formation.",
        "readout": "Both primary receipts must register the same strict write. All stations outside the two endpoints enter the admission and receipt census for successful formations. Own clock and held-code comparisons require admission and identical local instruments in both arms. Distances are native gateway distances from the nearest endpoint. Counts reuse observers across distinct preparations.",
        "scope": "The source changes the number of formed singlets by one at fixed total load. The all-single reference is a selected preparation. The formation count has no established identification with a scalar vacuum magnitude. The producer records the two terminal clock arms on matched preparations, with no subsequent free observation interval.",
        "boards": experiments,
    }
    args.output.write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
