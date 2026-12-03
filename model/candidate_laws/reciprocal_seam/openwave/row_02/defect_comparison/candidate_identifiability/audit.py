"""Compare branch receipts, signed shape, work and enclosing faces on all candidate IDs."""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import json
from pathlib import Path

from ..catalogue import CATALOGUE_SHA, FAMILIES, fetch_checked, sha256

HERE = Path(__file__).resolve().parent
DATA = HERE.parent
BOARDS = ("l13", "l202")
BRANCHES = ("lower", "upper")
FIELDS = ("signed_shape_class_id", "site_work_gaps", "bond_work_half_gaps", "positive_marked_seams")
SETTINGS = ("trial", "chart", "active_axis", "partner_axis", "source_seam_slot", "source_route_slot",
            "receiver_slot", "seam_sign")


def checked(path, expected):
    if sha256(path) != expected:
        raise ValueError(f"Wrong input digest for {path}")
    return path


def records(path):
    with gzip.open(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f)


def route(row):
    return tuple(int(row[name]) for name in ("component_id", "source_offset", "partner_offset", "receiver_offset"))


def features(row, signed_class):
    return (signed_class, *(int(row[name]) for name in FIELDS[1:]))


def feature_summary(footprints, classes):
    groups = defaultdict(lambda: defaultdict(list))
    readings = defaultdict(lambda: defaultdict(set))
    for component, row in footprints.items():
        branch = "lower" if int(row["lower_z"]) else "upper"
        key = features(row, classes[component])
        groups[key][branch].append(component)
        for name in ("site_work_gaps", "bond_work_half_gaps"):
            readings[branch][name].add(int(row[name]))
    mixed = {key: pop for key, pop in groups.items() if len(pop) == 2}
    example, pop = max(mixed.items(), key=lambda item: sum(map(len, item[1].values())))
    totals = {}
    for branch in BRANCHES:
        energy = {k: sorted(v) for k, v in readings[branch].items()}
        totals[branch] = {
            "footprints": sum(len(g.get(branch, [])) for g in groups.values()),
            "with_opposite_branch_at_identical_features": sum(len(g[branch]) for g in mixed.values()),
            "formation_work_values": energy,
            "max_over_min_for_positive_proportional_energy": {
                k: max(v) / min(v) for k, v in energy.items()
            },
        }
    return {
        "branches": totals,
        "observed_feature_groups": len(groups),
        "feature_groups_including_both_branches": len(mixed),
        "fewest_original_branch_labels_missed_by_any_deterministic_feature_lookup":
            sum(min(len(g[b]) for b in BRANCHES) for g in mixed.values()),
        "largest_mixed_group": {
            "features": dict(zip(FIELDS, example, strict=True)),
            "counts": {b: len(pop[b]) for b in BRANCHES},
            "example_component": {b: min(pop[b]) for b in BRANCHES},
        },
    }


def matched_settings(footprints, classes, original):
    groups = defaultdict(lambda: defaultdict(list))
    for key, row in original.items():
        component = key[0]
        if component not in footprints or row["active_axis"] != "Z":
            continue
        signature = features(footprints[component], classes[component]) + tuple(row[k] for k in SETTINGS)
        branch = BRANCHES[int(row["corrected_active"])]
        groups[signature][branch].append((*key, int(row["incoming_byte"])))
    mixed = {k: v for k, v in groups.items() if len(v) == 2}
    example, pop = max(mixed.items(), key=lambda item: sum(map(len, item[1].values())))
    return {
        "distinct_groups": len(groups), "groups_with_both_branches": len(mixed),
        "signed_deliveries_in_mixed_groups": {b: sum(len(v[b]) for v in mixed.values()) for b in BRANCHES},
        "example_fixed_features_and_settings": dict(zip(FIELDS + SETTINGS, example, strict=True)),
        "example_counts": {b: len(pop[b]) for b in BRANCHES},
        "example_component_source_partner_receiver_and_inbox_byte": {b: list(min(pop[b])) for b in BRANCHES},
    }


def run(cache):
    shape_meta = json.loads((DATA / "signed-shapes.json").read_text())
    topology_meta = json.loads((DATA / "particle_catalogue/transport-topology.json").read_text())
    recoil = json.loads((DATA / "recoil-readiness.json").read_text())
    manifest = json.loads(fetch_checked(cache / "catalogue.json", FAMILIES + "catalogue.json", CATALOGUE_SHA).read_text())
    panel_name = "property-measurements.json"
    panel = json.loads(fetch_checked(cache / panel_name, FAMILIES + panel_name, recoil["charge_panel_sha256"]).read_text())
    charge_bookings = panel["measurements"]["charge_panel"]["bookings"]
    color_bookings = {(p["board"], p["component_id"]): p for p in panel["measurements"]["added_colour_panel"]["bookings"]}
    mass_controls = {
        "native_recoil_or_stopping_work": recoil["native_proper_momentum_recoil_or_stopping_work_reading"],
        "native_rest_energy_phase": json.loads((DATA / "phase-weighing.json").read_text())["native_rest_energy_reading"],
        "native_rest_energies_two_drives": json.loads((DATA / "two-drive-recoil.json").read_text())["Reciprocal_Seam_v3_native_rest_energies"],
    }
    if any(v is not None for v in mass_controls.values()):
        raise ValueError("A tagged mass acquisition has appeared. Audit the new record and its calibration.")
    tables, receipts, filenames, board_rows = {}, {}, {}, {}
    for board in BOARDS:
        work_name = board + "-work-entropy.csv.gz"
        work_sha = shape_meta["footprint_inputs_sha256"][board]["work_entropy_csv_gz"]
        selection, count = {}, 0
        for row in records(checked(DATA / work_name, work_sha)):
            count += 1
            if bool(int(row["lower_z"])) != bool(int(row["upper_z"])):
                cid = int(row["component_id"])
                if cid in selection:
                    raise ValueError(f"Duplicate selected component on {board}: {cid}")
                selection[cid] = row
        tables[board], board_rows[board] = selection, count
        name = board + "-receipts.csv.gz"
        spec = manifest["files"][name]
        path = fetch_checked(cache / name, spec["url"], spec["sha256"])
        original = {}
        for r in records(path):
            key = route(r)
            if key in original:
                raise ValueError(f"Duplicate receipt on {board}: {key}")
            original[key] = r
        if len(original) != spec["rows"]:
            raise ValueError(f"Missing original receipt on {board}")
        receipts[board] = original
        filenames.update({work_name: work_sha, name: spec["sha256"]})
    classes = {b: {} for b in BOARDS}
    shape_name = "signed-shape-index.csv.gz"
    filenames[shape_name] = shape_meta["index_sha256"]
    for row in records(checked(DATA / shape_name, filenames[shape_name])):
        board, cid = row["board"], int(row["component_id"])
        if cid in tables[board]:
            if cid in classes[board]:
                raise ValueError("Duplicate signed-shape classification")
            classes[board][cid] = int(row["signed_shape_class_id"])
    result = {b: feature_summary(tables[b], classes[b]) for b in BOARDS}
    signed_counts = Counter()
    selected_outcomes = defaultdict(Counter)
    zero_ids = defaultdict(set)
    seen = set()
    topology_name = "particle_catalogue/transport-topology.csv.gz"
    filenames[topology_name] = topology_meta["table_sha256"]
    for row in records(checked(DATA / topology_name, filenames[topology_name])):
        board, key = row["board"], route(row)
        if (board, key) in seen:
            raise ValueError("Duplicate audited contour route")
        seen.add((board, key))
        r = receipts[board][key]
        if key[0] not in tables[board] or r["active_axis"] != "Z":
            continue
        branch = BRANCHES[int(r["corrected_active"])]
        signed_counts[board, key[0], branch] += 1
        outcome = row["outcome"]
        selected_outcomes[board, branch][outcome] += 1
        if outcome == "receiver_quiet":
            if int(row["covered_faces"]) != 3 or not any(int(row[k]) for k in ("source_left_curl", "source_right_curl")) or any(int(row[f"receiver_curl_{i}"]) for i in range(3)):
                raise ValueError("Quiet receiver classification differs from its face words")
            zero_ids[board, branch].add(key[0])
    if len(seen) != sum(map(len, receipts.values())):
        raise ValueError("Contour and original receipt domains differ")
    for board, rows in tables.items():
        result[board]["complete_footprints_checked"] = board_rows[board]
        result[board]["matched_feature_and_analyzer_comparison"] = matched_settings(rows, classes[board], receipts[board])
        for cid, row in rows.items():
            for b in BRANCHES:
                if signed_counts[board, cid, b] != int(row[b + "_z"]):
                    raise ValueError(f"Weak receipt tally differs at {board}:{cid}")
        for b in BRANCHES:
            counts = selected_outcomes[board, b]
            result[board]["branches"][b].update({
                "original_Z_deliveries": counts.total(),
                "contour_outcomes_on_these_same_deliveries": dict(sorted(counts.items())),
                "distinct_footprints_with_a_marked_source_and_quiet_receiver": len(zero_ids[board, b]),
            })
    matched_panels = []
    for booking in charge_bookings:
        board, key = booking["board"], route(booking)
        original = receipts[board][key]
        if key[0] not in tables[board] or original["active_axis"] != "Z":
            raise ValueError(f"Invalid candidate/charge link on {board}")
        branch = BRANCHES[int(original["corrected_active"])]
        color = color_bookings[board, key[0]]
        if any(color[k] != booking[k] for k in ("source", "partner", "receiver", "chart")):
            raise ValueError("Tagged charge and color preparations disagree")
        archived = booking["archived_terminal"]
        if archived["incoming_byte"] != int(original["incoming_byte"]) or archived["branch"] != branch:
            raise ValueError("Charge panel and original terminal reading differ")
        loop = color["branches"][branch]["finite_colour_loop"]
        matched_panels.append({
            "board": board, "component_id": key[0], "source_partner_receiver_offsets": list(key[1:]),
            "archived_branch": branch, "incoming_byte": archived["incoming_byte"],
            "matched_replica_charge_interval_95_code_units": booking["meter"][branch]["simultaneous_95"],
            "matched_replica_color_accepted": loop["accepted"], "matched_replica_color_dark": loop["dark_count"],
            "matched_replica_code_triplet_weight_upper_95": loop["code_colour_occupation_upper_95"],
        })
    filenames.update({panel_name: recoil["charge_panel_sha256"], "catalogue.json": CATALOGUE_SHA})
    return {"law": "Reciprocal Seam v3", "feature_key": list(FIELDS), "input_sha256": filenames,
            "boards": result, "same_route_replica_property_panels": matched_panels,
            "registered_native_mass_results": mass_controls}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, required=True, help="Directory for pinned public receipts and property panel")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(args.cache), indent=2, allow_nan=False) + "\n"
    path = HERE / "results.json"
    if args.verify:
        if output != path.read_text():
            raise ValueError("Candidate audit differs from deposit")
        print("Verified footprint census, matched weak receipts, enclosing contours, work bounds and tagged replica panels.")
    else:
        path.write_text(output)
        print(path)
