"""Inventory the charge-compatible lower weak-component reads on formed v3 stocks.

Historical replay of the registered December 1 preparation. Its material detector and archive identifiers belong to that acquisition.
"""
from model.candidate_laws.reciprocal_seam_history.source import archived_run_path
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from ..release.census import sha
from ...particles.measure import face
from ....reciprocal_seam_history.experiments.higgs_response.native import MANIFEST_SHA

HERE = Path(__file__).resolve().parent


def compare_partners(rows, sources):
    """Use the preceding address in each cyclic signed-chart panel as a mismatched partner."""
    raw = rows[sources, 36]
    active, partner = raw & 1, raw >> 1
    cross_count = opposite = equal = 0
    for chart in np.unique(rows[sources, 24]):
        panel = rows[sources, 24] == chart
        if panel.sum() >= 2:
            displaced = np.roll(partner[panel], 1)
            cross_count += len(displaced)
            opposite += int((displaced != active[panel]).sum())
            equal += int((displaced == active[panel]).sum())
    assert cross_count == opposite + equal
    return {"genuine_pairs": len(raw), "genuine_opposite": int((active != partner).sum()),
            "cyclically_reassigned_within_chart": cross_count, "reassigned_opposite": opposite,
            "excluded_singleton_panels": len(raw) - cross_count}


def scan(directory, receipt_path, complete):
    receipt = json.loads(receipt_path.read_text())
    if complete:
        input_base = receipt["native_input_provenance"]
        pins = {**input_base["geometry_sha256"], "rows.u8": input_base["rows_sha256"]}
    else:
        pins = receipt["inputs_sha256"]
    files = ["rows.u8", "neighbors.u32", "reverse.u8"]
    if not complete:
        files += ["core-mask.u8", "keys.u64"]
    for name in files:
        if sha(directory / name) != pins[name]:
            raise ValueError(f"Unrecognized archive member {name}")
    n = receipt["reporting_owners"] if complete else receipt["buffered_owners"]
    rows = np.memmap(directory / "rows.u8", mode="r", dtype="u1", shape=(n, 48))
    graph = np.memmap(directory / "neighbors.u32", mode="r", dtype="<u4", shape=(n, 3))
    reverse = np.memmap(directory / "reverse.u8", mode="r", dtype="u1", shape=(n, 3))
    keys = None if complete else np.memmap(directory / "keys.u64", mode="r", dtype="<u8", shape=(n,))
    core = None if complete else np.memmap(directory / "core-mask.u8", mode="r", dtype="u1", shape=(n,))
    def address(index):
        return str(int(index) if complete else int(receipt["key_offset_base"]) + int(keys[index]))

    # Start at every receiver so buffer-only senders still enter the slice inventory.
    deliveries = []
    overlap = {"held_reference_and_formed_joint_bits_on_same_source": 0,
               "formed_source_with_populated_blade_setting": 0,
               "formed_source_without_independent_returned_code_bits": 0}
    kinds = [0, 0]
    owner_roles = {"active_local_Z_down": 0, "passive_local_Z_down": 0,
                   "received_copy_Z_down_with_source_setting": 0, "distinct_reporting_owners_union": 0}
    for start in range(0, n, 200_000):
        block = rows[start:start + 200_000]
        reporting = np.ones(len(block), dtype=bool) if complete else core[start:start+len(block)] == 1
        assert (block[reporting, 47] == 1).all()
        copies = block[reporting, 37:40]
        kinds[0] += int(((copies >> 3) == 1).sum())
        kinds[1] += int(((copies >> 3) == 2).sum())
        is_formed = ((block[:, 37:40] >> 3) == 2) & reporting[:, None]
        pos, port = np.nonzero(is_formed)
        recv = start + pos
        src = graph[recv, port]
        assert ((src < n) & (reverse[recv, port] < 3)).all()
        s = rows[src]
        assert ((s[:, 2] == 2) & (s[:, 22] == 1) & (s[:, 23] == reverse[recv, port])).all()
        assert (s[:, 29] < 157).all() and (s[:, 30] < 24).all()
        # A booked blade setting is recorded even when the Choi analyzer never fired.
        joint = (s[:, 35] <= 3) & (s[:, 36] <= 3)
        held = (s[:, 31] <= 1) & (s[:, 32] <= 1)
        assert joint.all() and ((s[:, 31:33] == 255).all(axis=1) | held).all()
        overlap["formed_source_with_populated_blade_setting"] += len(s)
        overlap["formed_source_without_independent_returned_code_bits"] += int((~held).sum())
        overlap["held_reference_and_formed_joint_bits_on_same_source"] += int((held & joint).sum())
        expected = 16 | ((s[:, 35] & 1) << 1) | (s[:, 36] & 1)
        assert (rows[recv, 37+port] == expected).all()
        active_formed = reporting & (block[:, 22] == 1) & (block[:, 2] == 2)
        active_down = active_formed & ((block[:, 34] & 3) == 2) & ((block[:, 36] & 1) == 0)
        assert np.all(block[reporting & (block[:, 45] != 255), 46] <= 3)
        passive_down = reporting & (block[:, 45] == 2) & ((block[:, 46] & 2) == 0)
        inbound_down = np.zeros(len(block), dtype=bool)
        inbound_down[pos[((s[:, 34] & 3) == 2) & ((s[:, 36] & 1) == 0)]] = True
        for role, selected in (("active_local_Z_down", active_down), ("passive_local_Z_down", passive_down),
                               ("received_copy_Z_down_with_source_setting", inbound_down),
                               ("distinct_reporting_owners_union", active_down | passive_down | inbound_down)):
            owner_roles[role] += int(selected.sum())
        passive = graph[src, s[:, 3]]
        assert (passive < n).all()
        assert (rows[passive, 45] == (s[:, 34] >> 2)).all()
        assert (rows[passive, 46] == (s[:, 35] >> 1) | ((s[:, 36] >> 1) << 1)).all()
        deliveries.append(np.column_stack((src, recv, passive)))
    points = np.concatenate(deliveries)
    points = points[np.argsort(points[:, 0])]
    assert len(np.unique(points[:, 0])) == len(points) == kinds[1]
    src, recv, passive = points.T
    axes, bits = rows[src, 34], rows[src, 36]
    z = (axes & 3) == 2
    down = (bits & 1) == 0
    third = recv != passive
    idle_zz = third & (axes == 10) & (rows[src, 29] == 0)
    conditional = third & z & down
    witness = {}
    for label, selection in [("idle_ZZ_lower_weak_component", idle_zz & down),
                             ("idle_ZZ_upper_weak_component", idle_zz & ~down)]:
        i = int(np.flatnonzero(selection)[0])
        witness[label] = {"active_source": address(src[i]), "original_partner": address(passive[i]),
                          "receiving_observer": address(recv[i]), "chart": int(rows[src[i], 24]),
                          "source_initial_load": int(rows[src[i], 0]), "corrected_active_plus": int(bits[i] & 1),
                          "corrected_partner_plus": int(bits[i] >> 1),
                          "receiver_slot": int(reverse[src[i], rows[src[i], 23]])}
    curl_counterexamples = 0
    for a, r, p in points[conditional]:
        if any(sum(e[2] for e in face(graph, reverse, rows, int(r), k)) for k in range(3)):
            continue
        sl = int(rows[a, 3])
        sums = [sum(e[2] for e in face(graph, reverse, rows, owner, port))
                for owner, port in ((int(a), sl), (int(p), int(reverse[a, sl])))]
        if any(sums):
            curl_counterexamples += 1
            if "lower_component_with_lost_settled_face_mark" not in witness:
                witness["lower_component_with_lost_settled_face_mark"] = {
                    "active_source": address(a), "original_partner": address(p), "receiving_observer": address(r),
                    "source_face_sums": sums, "receiver_face_sums": [0, 0, 0],
                    "chart": int(rows[a, 24]), "pulse_trial": int(rows[a, 29]), "corrected_active_plus": 0}
    orientations = {}
    for load in (0, 2):
        j = idle_zz & (rows[src, 0] == load)
        orientations[str(load)] = {"down": int((j & down).sum()), "up": int((j & ~down).sum())}
    return {"level": receipt["level"], "reporting_receivers": receipt["reporting_owners"],
            "material_inputs_sha256": {k:pins[k] for k in files},
            "receiving_copies_held_then_formed": kinds, "formed_stock_and_reference_readout": overlap,
            "corrected_lower_weak_component_all_reporting_owners_by_role": owner_roles,
            "third_receiver_arrivals": int(third.sum()), "third_corrected_active_Z": int((z & third).sum()),
            "third_corrected_active_Z_down": int(conditional.sum()),
            "third_corrected_active_Z_up": int((third & z & ~down).sum()),
            "Z_down_receipts_with_forming_face_mark_and_three_zero_receiving_curls": curl_counterexamples,
            "third_idle_ZZ_matched_partner_control": compare_partners(rows, src[idle_zz]),
            "third_idle_ZZ_active_by_source_initial_load": orientations, "named_witnesses": witness}


def level13_precursor(directory):
    manifest_path = directory / "manifest.json"
    if sha(manifest_path) != MANIFEST_SHA["level13"]:
        raise ValueError("Unexpected precursor Level 13 manifest")
    pinned = json.loads(manifest_path.read_text())["provenance"]["metadata_sha256"]["detector-counts.npz"]
    counts = directory / "detector-counts.npz"
    if sha(counts) != pinned:
        raise ValueError("Changed precursor Level 13 population")
    with np.load(counts, allow_pickle=False) as data:
        n, equal = data["formed_n"], data["formed_return_equal"]
        assert n.shape == equal.shape == (120, 157, 3, 3) and (equal <= n).all()
        return {"source_release": "20261201-coupled-v2", "manifest_sha256": MANIFEST_SHA["level13"],
                "detector_counts_sha256": pinned, "formed_bookings": int(n.sum()),
                "active_Z_bookings": int(n[:, :, 2, :].sum()),
                "both_Z_idle_bookings": int(n[:, 0, 2, 2].sum()),
                "both_Z_idle_corrected_equal": int(equal[:, 0, 2, 2].sum()),
                "scope": "Whole-sphere material counts. Association with v3 is subject to a separate verified material-identity certificate. The table retains equality, with no active-bit or receiving-address split."}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("level10", type=Path)
    parser.add_argument("level202", type=Path)
    parser.add_argument("--level13-material", type=Path)
    parser.add_argument("--output", type=Path, default=HERE / "electron-search.json")
    args = parser.parse_args()
    boards = [scan(args.level10, archived_run_path("level10-observer0.json"), True),
              scan(args.level202, archived_run_path("level202-r3000/level202-central.json"), False)]
    result = {"release":"20261201-versioned-v3", "boards": boards}
    if args.level13_material:
        result["level13_precursor_population"] = level13_precursor(args.level13_material)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
