"""Transfer the controlled birth-pair energy measurement to verified native bookings."""
import argparse
import gzip
import hashlib
import json
from fractions import Fraction
from pathlib import Path

import numpy as np

from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked
from ..candidate_identifiability.audit import checked, records

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
COLLIDER_DATA = HERE.parents[7] / "large-defect-collider" / "docs/LSS/data"
COVERAGE_SHA = "12350e1bf28dd99cf006a826e5fcd067e017b1067d7d316ca0f792d3cd0287a9"
EXCHANGE_SHA = "6ae83314e8d822e2c54c04b0a572fac3d7c8b8e54bd196bb36577e5eb9e37928"
THRESHOLD_SHA = "74894b2960f41769dc2a0f9a24cbb8252573ada72339c883a2667a582c42b221"
LABELS = ("neither_Z", "lower_only", "upper_only", "both_Z")


def require(condition, detail):
    if not np.all(condition):
        raise ValueError(detail)


def board_scan(board, census, geometry, mouths, manifest, cache, collider):
    release = census["boards"][board]
    archive = release["descriptorDownload"]
    raw = gzip.decompress(checked(collider / archive["file"], archive["sha256"]).read_bytes())
    require(hashlib.sha256(raw).hexdigest() == release["descriptorsSHA256"], "Source descriptors differ")
    dtype = np.dtype([tuple(field) for field in census["descriptorFields"]])
    births = np.frombuffer(raw, dtype=dtype)
    sources = np.ascontiguousarray(births["source"], dtype=np.int64)
    require(dtype.itemsize == census["bytesPerDescriptor"] and len(births) == release["indexed"], "Unexpected domain")
    require(births["source"][1:] > births["source"][:-1], "Repeated or unordered source")
    require(births["source"] != births["partner"], "Birth within one owner")
    require(births["predicate_mask"] == (1 << len(census["predicateBits"])) - 1, "Incomplete booked source")
    for side in ("source", "partner"):
        require(mouths[births[side+"_frame"], births[side+"_slot"]] == births[side+"_gateway"],
                "Booked material gateway differs")

    summary_file = "l13-summary.json" if board == "l13" else "l202-work-entropy.json"
    summary = json.loads((DATA / summary_file).read_text())
    name = board + "-work-entropy.csv.gz"
    work_hash = summary["sha256_of_per_footprint_csv_gz"]
    footprint_rows = sorted((int(r["component_id"]), int(r["edges"]), int(r["lower_z"]), int(r["upper_z"]))
                            for r in records(checked(DATA / name, work_hash)))
    ids, edges, lower, upper = np.ascontiguousarray(np.array(footprint_rows, dtype=np.int64).T)
    classes = (lower > 0).astype(np.int8) + 2 * (upper > 0)
    complete = births["shape"] > 0
    observed_ids, source_counts = np.unique(births["record"][complete], return_counts=True)
    require(np.array_equal(observed_ids, ids) and np.array_equal(source_counts, edges), "Footprint or seam coverage differs")
    labels = np.full(len(births), -1, dtype=np.int8)
    labels[complete] = classes[np.searchsorted(ids, births["record"][complete])]

    name = board + "-receipts.csv.gz"
    source = manifest["files"][name]
    receipts = fetch_checked(cache / name, source["url"], source["sha256"])
    tagged = {i: set() for i in range(4)}
    tally = np.zeros((len(ids), 2), dtype=np.int16)
    for row in records(receipts):
        if row["active_axis"] != "Z":
            continue
        offset = int(row["source_offset"])
        index = int(np.searchsorted(sources, offset))
        birth = births[index]
        require((int(birth["source"]), int(birth["partner"]), int(birth["record"]), int(birth["source_slot"])) ==
                (offset, int(row["partner_offset"]), int(row["component_id"]), int(row["source_seam_slot"])),
                "Z receipt refers to a different formation")
        slot = np.searchsorted(ids, int(birth["record"]))
        tally[slot, int(row["corrected_active"])] += 1
        tagged[int(labels[index])].add(offset)
    require(np.array_equal(tally[:, 0], lower) and np.array_equal(tally[:, 1], upper), "Z audit missed receipts")

    direct = []
    for case in geometry["cases"]:
        if case["board"] != board:
            continue
        f = case["formation"]
        index = int(np.searchsorted(sources, f["source_offset"]))
        birth = births[index]
        require(int(birth["record"]) == f["component_id"] and int(birth["partner"]) == f["partner_offset"]
                and int(birth["source"]) == f["source_offset"], "Measured exchange fixture differs")
        direct.append({"footprint": f["component_id"], "source": f["source_offset"],
                       "original_footprint_Z_label": LABELS[int(labels[index])]})
    return {"strict_sources": len(births), "complete_footprints": len(ids),
            "supplemental_sources": int((~complete).sum()), "given_controlled_preparation": {
                label: {"complete_footprints": int((classes == i).sum()),
                        "forming_pairs_in_these_footprints": int((labels == i).sum()),
                        "distinct_forming_sources_with_own_Z_receipt": len(tagged[i])}
                for i, label in enumerate(LABELS)},
            "direct_energy_sources_in_birth_campaign": direct, "work_sha256": work_hash,
            "descriptor_sha256": release["descriptorsSHA256"], "original_receipts_sha256": source["sha256"]}


def measure(cache, collider):
    census = json.loads(checked(collider / "catalogue-birth-coverage.json", COVERAGE_SHA).read_text())
    audit = json.loads(checked(collider / "birth-exchange-audit.json", EXCHANGE_SHA).read_text())
    geometry = json.loads(checked(collider / "compact-cells.json", audit["inputs_sha256"]["compact-cells.json"]).read_text())
    campaign = json.loads(checked(collider / "birth-campaign.json", audit["inputs_sha256"]["birth-campaign.json"]).read_text())
    receipts = checked(collider / "birth-receipts.bin", campaign["receipt_sha256"])
    require(receipts.stat().st_size == 32 * campaign["completed"] and campaign["exchange_intervals_cover"] == campaign["completed"],
            "Exchange receipt coverage differs")
    table = json.loads(checked(collider / "material-ports.json", census["materialSHA256"]).read_text())
    mouths = np.array(table["material_ports_by_slot"])
    require(mouths.shape == (6, 3) and all(len(set(frame)) == 3 for frame in mouths), "Gateway overlap")
    edges = {tuple(sorted(edge)) for edge in geometry["internal"]}
    require(len(edges) == 30 and all(a != b for a, b in edges), "Irregular native edge list")
    degrees = [sum(p in edge for edge in edges) for p in range(12)]
    require(degrees == [5] * 12, "Changed native edge degree")
    # Each internal seam incident to either occupied mouth has click probability 1/4.
    fixed = 2 * degrees[0] * Fraction(1, 4)
    p = {"strict_birth": Fraction(1), "recorded_end_control": Fraction(1, 2), "symmetric_control": Fraction(0)}
    predictions = {key: str(fixed + value) for key, value in p.items()}
    require(list(map(float, (fixed+v for v in p.values()))) ==
            [audit["birth_singlet_exchange_energy"], audit["position_marked_exchange_energy"],
             audit["symmetric_exchange_energy"]], "Independent matrix comparison differs")
    manifest_path = fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA)
    manifest = json.loads(manifest_path.read_text())
    boards = {b: board_scan(b, census, geometry, mouths, manifest, cache, collider) for b in ("l13", "l202")}

    threshold = json.loads(checked(DATA.parent / "neutral-pair-threshold.json", THRESHOLD_SHA).read_text())
    alternatives = threshold["work_completions_in_apparatus_gaps"]
    gains = [Fraction(a["prepared_neutral_reference"]) - Fraction(a["neutral_two_region_output_above_five_vacancies"])
             for a in alternatives]
    require(gains == [1, 1] and [Fraction(a["charged_endpoint"]) for a in alternatives] == [1, 2], "Offset test differs")
    for reading in threshold["withheld_storage_comparisons"]:
        require(reading["two_predictions"] == [reading["recorded_weight_gain_in_gaps"]] * 2, "Work controls disagree")
    indexed = sum(b["strict_sources"] for b in boards.values())
    direct_count = sum(len(b["direct_energy_sources_in_birth_campaign"]) for b in boards.values())
    return {"scope": "Local mean exchange energy of a freshly prepared original source pair on its marked gateway. "
                     "Homogeneous open exchange, all other ports weak-upper. Sources within a footprint are separate preparations.",
            "geometry_sha256": COVERAGE_SHA, "energy_matrix_audit_sha256": EXCHANGE_SHA,
            "internal_neighbor_count_per_end": degrees[0], "distinct_incident_internal_seams": 2*degrees[0],
            "conditional_mean_pair_exchange_gaps_by_preparation": predictions,
            "all_ports_upper_reference_exchange_gaps": 0, "held_shared_contact_all_arms_exchange_gaps": str(fixed),
            "source_pairs_with_local_theorem_geometry": indexed,
            "sources_covered_by_theorem_without_direct_birth_energy_campaign": indexed - direct_count,
            "direct_energy_campaign": {"distinct_sources": direct_count, "all_configurations": campaign["completed"],
                                       "configurations_whose_readout_interval_covers_finite_prediction": campaign["exchange_intervals_cover"],
                                       "new_acquisitions_in_this_scan": 0},
            "boards": boards, "native_rest_energies_measured_in_this_scan": 0,
            "offset_control": {"operation": "Add one site-meter gap per conserved weak constituent to the energy assignment. "
                                             "The two neutral preparations and their charged outputs have the same constituent count, "
                                             "so their formation work and subsequent fixed-stock storage gains agree.",
                               "native_write_columns_preserving_weak_and_colour_counts":
                               threshold["native_repair_columns_with_weak_and_colour_count_conservation"],
                               "alternative_charged_endpoint_energies_in_site_work_gaps": [1, 2],
                               "formation_work_in_both_assignments_in_site_work_gaps": 1,
                               "held_out_storage_readings_reproduced_by_both": len(threshold["withheld_storage_comparisons"]),
                               "source_result_sha256": THRESHOLD_SHA}}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Pinned original receiver records")
    parser.add_argument("--collider-data", type=Path, default=COLLIDER_DATA)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(measure(args.cache, args.collider_data), indent=2) + "\n"
    if args.verify:
        require(output == (HERE / "birth-energy.json").read_text(), "Birth-energy scan differs")
        print("Verified exhaustive pair geometry, branch receipts, direct campaign and offset control.")
    else:
        print(output, end="")
