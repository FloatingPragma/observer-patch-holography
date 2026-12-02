"""Look for two source-sensitive pulse ranges at one receiver in the released Level 202 core."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ....coupled.spin_test.archive import random_words
from ....coupled.spin_test.native import NUMERIC_OFFSET, PROBABILITIES
from ....experiments.neutral_current.native_preparation import TABLE_HASH
from ..release.census import scan


HERE = Path(__file__).resolve().parent
V3 = HERE.parents[1]
RESULT = HERE / "slice-flight-census.json"


def run(material, table):
    reference = V3 / "runs/level202-r3000/level202-central.json"
    manifest = json.loads(reference.read_text())
    boundary = manifest["material_boundary"]
    if not boundary["core_certified"] or boundary["potentially_dependent_core_after_terminal_reads"] != 0:
        raise ValueError("Reporting core lacks a complete terminal measurement")
    # Authenticate raw inputs and match every buffered booking to the two
    # reciprocal bits at its sole neighbour, including across the core boundary.
    audit = scan(material, reference, complete=False)
    registered = json.loads((HERE.parent / "release/results.json").read_text())["boards"]
    if audit != next(board for board in registered if board["level"] == 202):
        raise ValueError("Material census differs from the registered run")
    blob = table.read_bytes()
    if sha256(blob).hexdigest() != TABLE_HASH:
        raise ValueError("Native response calibration differs")
    probabilities = np.frombuffer(blob, dtype="<f8", offset=NUMERIC_OFFSET,
                                  count=PROBABILITIES).reshape(120, 157, 24, 2)
    n = manifest["buffered_owners"]
    rows = np.memmap(material / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
    peers = np.memmap(material / "neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    reverse = np.memmap(material / "reverse.u8", mode="r", dtype="u1", shape=(n, 3))
    keys = np.memmap(material / "keys.u64", mode="r", dtype="<u8", shape=(n,))
    core = np.memmap(material / "core-mask.u8", mode="r", dtype="u1", shape=(n,))
    home_key = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    home = int(np.searchsorted(keys, home_key))
    if keys[home] != home_key or core[home] != 1:
        raise ValueError("Observer 0 was not found in the reporting core")

    # Route counts are grouped by reporting source / reporting receiver, in
    # that order. Every source reaching the receiving core is interrogated.
    routes = np.zeros((2, 2), dtype=np.int64)
    held = nonidle = raw_changed = corrected_changed = either_changed = 0
    center_changes = 0
    for start in range(0, n, 1 << 18):
        block = rows[start:start + (1 << 18)]
        sources = start + np.flatnonzero(block[:, 22] == 1)
        slots = rows[sources, 23]
        destinations = peers[sources, slots]
        incoming_slots = reverse[sources, slots]
        mutually_enrolled = ((rows[sources, 7] >> slots) & 1) & ((rows[destinations, 7] >> incoming_slots) & 1)
        if np.any(sources == destinations) or np.any(mutually_enrolled != 1):
            raise ValueError("A native copy is not one enrolled hop from its source")
        np.add.at(routes, (core[sources], core[destinations]), 1)

        selected = (core[destinations] == 1) & (rows[sources, 2] == 1)
        senders, receivers = sources[selected], destinations[selected]
        chart, trial, analyzer = rows[senders, 24], rows[senders, 29], rows[senders, 30]
        draws = np.column_stack([
            (random_words(manifest["base_seed"], keys[senders], stream) >> 11) * 2.0**-53
            for stream in (50, 51)
        ])
        realized = draws < np.clip(probabilities[chart, trial, analyzer], 0, 1)
        idle = draws < np.clip(probabilities[chart, 0, analyzer], 0, 1)
        if not np.array_equal(realized, rows[senders, 31:33]):
            raise ValueError("Original native detector bits failed to reproduce")
        changed = realized != idle
        changed_copy = changed.any(axis=1)
        held += len(senders)
        nonidle += int(np.count_nonzero(trial))
        raw_changed += int(np.count_nonzero(changed[:, 0]))
        corrected_changed += int(np.count_nonzero(changed[:, 1]))
        either_changed += int(np.count_nonzero(changed_copy))
        center_changes += int(np.count_nonzero(changed_copy & (receivers == home)))

    received = audit["reporting_received_copies"]
    inbound = audit["reporting_incoming_copy_count_histogram_zero_one_two_three"]
    if int(routes[1].sum()) != audit["reporting_terminal_appointments"] or int(routes[:, 1].sum()) != received:
        raise ValueError("Source and receiver core boundaries are inconsistent")
    if held != audit["reporting_received_copies_held_stock_then_formed_pair"][0] or any(inbound[2:]):
        raise ValueError("Candidate receipts or receiver exclusivity are inconsistent")
    return {
        "release": manifest["release"], "core_radius": manifest["core_radius"],
        "halo_rings": manifest["halo_rings"], "buffered_owners": n, "reporting_owners": audit["reporting_owners"],
        "reporting_owners_with_possible_exterior_dependence_at_terminal_read": 0,
        "reporting_granted_sources": audit["reporting_terminal_appointments"],
        "source_core_to_receiver_core": int(routes[1, 1]),
        "source_core_to_receiver_halo": int(routes[1, 0]),
        "source_halo_to_receiver_core": int(routes[0, 1]),
        "buffered_verified_bookings": int(routes.sum()),
        "reporting_receivers_by_number_of_incoming_material_copies_zero_one_two_three": inbound,
        "all_classes_core_received_material_copies_by_enrolled_range": {"one_hop": received, "other": 0},
        "held_stock_interventions_at_sources_of_core_receipts": {
            "realized_settings_compared_to_matched_idle": held,
            "distinct_from_idle_word": nonidle,
            "one_hop_copies_changed_on_raw_read": raw_changed,
            "one_hop_copies_changed_on_chart_corrected_read": corrected_changed,
            "one_hop_copies_changed_on_either_read": either_changed,
            "realized_vs_idle_responses_at_two_ranges_in_one_reporting_receiver": 0,
        },
        "reporting_receiver_with_two_distinct_enrolled_material_ranges": 0,
        "observer_zero": {"key_offset": home_key, "received_material_copies": int((rows[home, 37:40] != 255).sum()),
                          "changed_material_copies": center_changes},
        "photon_speed_over_c": None,
        "scope": "All native terminal copies into the certified Level 202 reporting core. For each held-stock sender, replace its realized word with idle at the same chart, analyzer and fixed detector draws. Range counts enrolled reciprocal seams. The release has no free-field flight timestamp on these copies. A material pulse response does not determine helicity or photon identity.",
        "input_sha256": {**audit["material_inputs_sha256"], "native_response_table": TABLE_HASH},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("table", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    result = run(args.material, args.table)
    if args.verify:
        if result != json.loads(RESULT.read_text()):
            raise ValueError("Slice pulse census differs from its registered receipt")
    else:
        print(json.dumps(result, indent=2))
