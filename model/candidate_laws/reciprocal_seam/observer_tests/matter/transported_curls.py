"""Compare settled face sums with a booked original weak half at its receiver."""
import argparse
import json
from pathlib import Path

import numpy as np

from ...complete_journal import base_records
from ...particles.measure import face


HERE = Path(__file__).resolve().parent
REGISTERED = HERE.parents[1] / "runs" / "level10-observer0.json"


def census(directory):
    base, _, _ = base_records(directory)
    receipt = json.loads(REGISTERED.read_text())
    if base != receipt["native_input_provenance"]:
        raise ValueError("Expected the registered Level 10 preparation")
    n = base["owners"]
    rows = np.memmap(directory / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
    graph = np.memmap(directory / "neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    reverse = np.memmap(directory / "reverse.u8", mode="r", dtype="u1", shape=(n, 3))
    booked = np.flatnonzero((rows[:, 2] == 2) & (rows[:, 22] == 1))
    witness = None
    thirds = 0
    zero_at_receiver = 0
    nonzero_at_source_and_zero_at_receiver = 0
    for source in booked:
        source_slot = int(rows[source, 3])
        partner = int(graph[source, source_slot])
        route = int(rows[source, 23])
        receiver = int(graph[source, route])
        if receiver == partner:
            continue
        thirds += 1
        assert rows[partner, 2] == 2 and graph[partner, rows[partner, 3]] == source
        raw, corrected = (int(rows[source, k]) for k in (35, 36))
        assert rows[partner, 45] == rows[source, 34] // 4
        assert rows[partner, 46] == (raw >> 1) | ((corrected >> 1) << 1)
        back = int(reverse[source, route])
        assert rows[receiver, 37 + back] == (16 | ((raw & 1) << 1) | (corrected & 1))
        receiver_faces = [face(graph, reverse, rows, receiver, slot) for slot in range(3)]
        if any(sum(e[2] for e in walk) for walk in receiver_faces):
            continue
        zero_at_receiver += 1
        source_faces = [face(graph, reverse, rows, int(source), source_slot),
                        face(graph, reverse, rows, partner, int(reverse[source, source_slot]))]
        source_curls = [sum(e[2] for e in walk) for walk in source_faces]
        if any(source_curls):
            nonzero_at_source_and_zero_at_receiver += 1
            if witness is None:
                witness = {
                    "source": int(source), "partner": partner, "receiver": receiver,
                    "receiver_slot": back, "source_face_sums": source_curls,
                    "receiver_face_sums": [0, 0, 0], "source_faces": source_faces,
                    "receiver_faces": receiver_faces, "receiver_bits_raw_corrected": [raw & 1, corrected & 1],
                    "original_partner_bits_raw_corrected": [raw >> 1, corrected >> 1],
                }
    return {
        "law": "Reciprocal Seam v3", "level": base["level"], "seed": base["seed"],
        "reporting_owners": n, "primary_rows_sha256": base["rows_sha256"],
        "acquired_original_halves": len(booked), "third_observer_arrivals": thirds,
        "all_three_receiving_face_sums_zero": zero_at_receiver,
        "nonzero_forming_face_sum_and_all_receiving_face_sums_zero": nonzero_at_source_and_zero_at_receiver,
        "first_witness_in_native_source_order": witness,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("preparation", type=Path)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(census(args.preparation), indent=2)
    if args.output:
        args.output.write_text(result + "\n")
    else:
        print(result)
