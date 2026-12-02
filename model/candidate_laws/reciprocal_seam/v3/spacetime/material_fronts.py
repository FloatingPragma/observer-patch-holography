"""Audit native material and hand observations of the central v16 origin cohort."""

import argparse
from collections import Counter, defaultdict
import json
from pathlib import Path

import numpy as np

from ...coupled.spin_test.archive import check_spin_clocks
from ...openwave.row_28.clocked_waist_ambiguity import STOP
from ...openwave.row_30.cross_level import RUNS, central_reads, enrolled_graph, level202_rows, require


HERE = Path(__file__).resolve().parent


def audit(material):
    folder = RUNS / "level202-r3000"
    manifest = json.loads((folder / "level202-central.json").read_text())
    reads = central_reads(folder / manifest["journal"], manifest, max_version=STOP)
    lookup = level202_rows(material, manifest)
    def row(owner):
        return lookup(np.uint64(owner))
    neighbors = enrolled_graph(row)
    home = int(manifest["observer_native_address"]) - int(manifest["key_offset_base"])
    views = {home, *neighbors(home).values()}
    require(len(views) == 4, "Expected the central station and its three enrolled peers")
    sources, active_records = [], []
    formed = three_stations = independent_second_hand = 0
    active_copy_views = Counter()
    instruments = defaultdict(list)
    example = None
    for owner, (version, slot, load) in sorted(reads.items()):
        peers, record = row(owner)
        require(record[0] == load and record[47] == 1, "Material origin or core certificate differs")
        if record[22] != 1:
            continue
        source_kind = int(record[2])
        require(source_kind in (1, 2), "Missing held or formed preparation")
        dest = peers[record[23]]
        dest_peers, received = row(dest)
        inbound = dest_peers.index(owner)
        require(neighbors(owner)[int(record[23])] == dest and neighbors(dest)[inbound] == owner,
                "Terminal route lacks matched primary enrollment")
        require(record[25] == record[27] and record[26] == record[28], "Sharp mouth pointer differs")
        raw, corr = (record[31:33] if source_kind == 1 else record[35:37] & 1)
        require(received[37 + inbound] == 8 * source_kind + 2 * raw + corr,
                "Receiving copy differs from active material reading")
        active_copy_views[len({owner, dest} & views)] += 1
        endpoints = {owner, dest}
        if source_kind == 2:
            formed += 1
            partner = peers[record[3]]
            _, untouched = row(partner)
            require(untouched[45] == record[34] // 4
                    and untouched[46] == ((record[35] >> 1) & 1) + ((record[36] >> 1) & 1) * 2,
                    "Passive partner failed to reproduce its own half's reading")
            endpoints.add(partner)
            if len(endpoints) == 3:
                three_stations += 1
                if example is None:
                    example = {"active_offset": owner, "initial_report_version": version,
                               "active_raw_corrected_bits": [int(raw), int(corr)],
                               "booked_receiver_offset": dest, "peer_copy_byte": int(received[37 + inbound]),
                               "passive_partner_offset": partner, "partner_axis_and_bits": untouched[45:47].tolist()}
        local_hands = {i for i in endpoints if int(row(i)[1][33]) < 16}
        independent_second_hand += int(len(local_hands) > 1)
        require(local_hands == {owner}, "Unexpected second clock at a material endpoint")
        exposures = [int.from_bytes(record[s:s + 2], "little") for s in (40, 42)]
        instruments[source_kind, *exposures, int(record[33])].append((owner, version))
        sources.append(owner)
        active_records.append(record)
    check_spin_clocks(np.asarray(sources, dtype=np.uint64), np.asarray(active_records), manifest["base_seed"])

    # Test whether the native hand observables and stock class alone distinguish
    # central *report* depths. These versions are independent of a booked hand's exposure.
    multiple_depths = [members for members in instruments.values() if len({v for _, v in members}) > 1]
    require(multiple_depths, "No different-range material hand collision in the selected cohort")
    longest = max(multiple_depths, key=lambda group: max(v for _, v in group) - min(v for _, v in group))
    near, far = min(longest, key=lambda p: (p[1], p[0])), max(longest, key=lambda p: (p[1], -p[0]))
    hand_signature = next(signature for signature, members in instruments.items() if members is longest)
    return {
        "schema": "reciprocal-seam-v3.material-fronts.v1",
        "central_owner_offset": home, "last_central_version": STOP, "archived_origin_count": len(reads),
        "booked_held_sources": len(sources) - formed, "booked_formed_sources": formed,
        "reciprocal_active_bit_copies_verified": len(sources), "untouched_partner_reads_verified": formed,
        "formed_appointments_with_three_distinct_stations": three_stations,
        "three_station_example": example,
        "bookings_by_number_of_four_views_with_active_outcome": [active_copy_views[k] for k in range(5)],
        "source_hands_with_exposures_and_all_four_click_bits_replayed": len(sources),
        "bookings_with_hand_at_a_second_material_endpoint": independent_second_hand,
        "bookings_whose_hand_and_stock_class_recur_at_different_central_report_versions": sum(map(len, multiple_depths)),
        "equal_hand_example": {"stock_class_exposure_out_exposure_back_hand_bits": list(hand_signature),
                               "near_owner_offset_and_central_version": near,
                               "far_owner_offset_and_central_version": far},
        "native_journal_sha256": manifest["journal_file_sha256"],
        "material_sha256": {name: manifest["inputs_sha256"][name]
                            for name in ("keys.u64", "rows.u8", "neighbors.u32", "core-mask.u8")},
        "scope": "The source list comprises all initial facts in observer 0's archived version-16 prefix. Booked active read and booked peer copy are the same outcome; the untouched partner measures the other half of a formed pair. The four hand clicks use matched preparations at a single booked source. Their exposures follow its chart word and pulse setting. The report version, hand exposure, and transported mouth pointer have distinct calibration. A reception-time difference of one material crest across independent stations is absent from this menu.",
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("material", type=Path)
    cli.add_argument("--verify", action="store_true")
    args = cli.parse_args()
    output = json.dumps(audit(args.material), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "material-fronts.json").read_text(), "Material-front receipt differs")
    else:
        print(output, end="")
