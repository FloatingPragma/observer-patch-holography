"""Compare the enclosing rims of every original lower booking in the charge/colour panel."""

import argparse
import json
from pathlib import Path

import numpy as np

from ....row_12.moving_endpoint.read import enclosing
from ..catalogue import fetch_checked, sha256
from ..inverse_catalogue import material
from ..level202 import CERTIFICATE, MATERIAL
from ..particle_catalogue.transport_topology import reporting_mask


HERE = Path(__file__).resolve().parent


def reciprocal_slots(graph):
    """Recover the reciprocal slot of every in-shard link from its two rows."""
    size = len(graph)
    reverse = np.full((size, 3), 255, dtype=np.uint8)
    owners = np.arange(size)
    for slot in range(3):
        present = graph[:, slot] < size
        matches = graph[graph[present, slot]] == owners[present, None]
        assert np.all(matches.sum(axis=1) == 1)
        reverse[present, slot] = matches.argmax(axis=1)
    return reverse


def measure(caches):
    panel_path = HERE / "results.json"
    field_path = HERE.parents[2] / "row_01" / "collider-field.json"
    panels = json.loads(panel_path.read_bytes())["same_route_replica_property_panels"]
    fields = json.loads(field_path.read_bytes())["fixtures"]
    emitters = {(f["board"], f["birth"]["component_id"], f["birth"]["source_offset"],
                 f["birth"]["partner_offset"]) for f in fields}
    assert len(emitters) == len(fields)
    panel = [p for p in panels if p["archived_branch"] == "lower"]
    readings = []
    native_digests = {}
    for board, cache in caches.items():
        digests = {}
        graph, rows, keys = material(cache, board, digests)
        core = reporting_mask(board, cache, graph, digests).astype(bool, copy=False)
        if board == "l13":
            reverse = reciprocal_slots(graph)
        else:
            name = "reverse.u8"
            digests[name] = json.loads(CERTIFICATE.read_bytes())["inputs_sha256"][name]
            path = fetch_checked(cache / name, MATERIAL + name, digests[name])
            reverse = np.memmap(path, mode="r", dtype="u1", shape=(len(rows), 3))
        native_digests[board] = digests
        for p in panel:
            if p["board"] != board:
                continue
            tag = p["source_partner_receiver_offsets"]
            source, partner, receiver = np.searchsorted(keys, tag)
            assert keys[[source, partner, receiver]].tolist() == tag
            assert core[[source, partner, receiver]].all() and partner != receiver
            source_row = rows[source]
            assert source_row[2] == 2 and source_row[22] == 1 and source_row[34] & 3 == 2
            forming, booked = source_row[[3, 23]]
            assert graph[source, forming] == partner and graph[source, booked] == receiver
            incoming = reverse[source, booked]
            assert graph[receiver, incoming] == source
            raw, corrected = (int(v) for v in source_row[[35, 36]])
            assert corrected & 1 == 0
            assert rows[partner, 45] == source_row[34] // 4
            assert rows[partner, 46] == (raw >> 1) + (corrected & 2)
            word = 16 + 2 * (raw & 1) + (corrected & 1)
            assert rows[receiver, 37 + incoming] == word == p["incoming_byte"]
            rims, stable, covered = enclosing(rows, graph, reverse, core,
                                               np.array([source, receiver]))
            assert covered.all()
            passes = bool(rims[0] != 0 and rims[0] == rims[1] and stable.all())
            readings.append(dict(board=board, footprint=p["component_id"],
                source_partner_receiver_offsets=tag, incoming_byte=word,
                corrected_weak_Z_branch="lower",
                matched_replica_charge_interval_95_code_units=p["matched_replica_charge_interval_95_code_units"],
                source_receiver_rim_sums=rims.tolist(),
                source_receiver_preserved_by_all_one_face_enlargements=stable.tolist(),
                same_nonzero_rim_after_all_enlargements=passes,
                emitter_pair_used_in_separate_field_assay=(board, p["component_id"], *tag[:2]) in emitters))
    assert len(readings) == len(panel)
    return dict(panel_sha256=sha256(panel_path), field_assay_sha256=sha256(field_path),
                native_sha256=native_digests, tagged_panel_bookings=len(panels),
                original_lower_bookings=len(readings),
                passing_same_nonzero_rims=sum(r["same_nonzero_rim_after_all_enlargements"] for r in readings),
                separate_field_emitter_matches=sum(r["emitter_pair_used_in_separate_field_assay"] for r in readings),
                field_scope="Matches the forming ports. The separate remote assay prepares its own species and electric pulse.",
                readings=readings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--level13-cache", type=Path, required=True)
    parser.add_argument("--level202-cache", type=Path, required=True)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = measure({"l13": args.level13_cache, "l202": args.level202_cache})
    if args.verify:
        assert result == json.loads((HERE / "tagged-rims.json").read_bytes())
        print("Verified original lower bookings, receiving words, rim enlargements and field-emitter joins.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
