"""Replay the Mamenas-Visser observers' catalogue or print its measured entries."""
import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ..particle_search import observer_histories
from . import collective, local

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "records.json"
SEED = 730191


def local_entries(survey):
    entries, histories, changing, unresolved = {}, {}, [], []
    for lot, readers in local.read_archives(survey).items():
        signatures = [[(r["entry"], r.get("port_in_common_chart")) for r in panels] for panels in readers.values()]
        histories[lot] = readers
        if signatures[0] != signatures[1] or any("unresolved" in s[0] for s in signatures[0]):
            unresolved.append(lot)
        elif signatures[0][0] != signatures[0][-1]:
            changing.append(lot)
        else:
            label = signatures[0][0][0]
            entries.setdefault(label, []).append(lot)
    return {"stable_lots_by_entry": entries, "changing_lots": changing, "unresolved_lots": unresolved}, histories


def joint_entries(survey):
    findings, certified, aligned, quiet, undecided = {}, [], [], [], []
    for lot, labs in survey["archives"].items():
        a, b = (collective.certify(lab, survey["radius"]) for lab in labs)
        findings[lot] = [a, b]
        if a["ports_in_common_chart"] != b["ports_in_common_chart"] or a["entry"] != b["entry"]:
            undecided.append(lot)
        elif a["entry"] == "no resolved group":
            quiet.append(lot)
        elif a["entry"] == "aligned ports, coherence unresolved":
            aligned.append(lot)
        elif a["entry"] == "genuine joint entanglement" and a["certified_phases"] == b["certified_phases"]:
            certified.append({"lot": lot, "ports": a["ports_in_common_chart"], "phases": a["certified_phases"],
                              "fidelity_lower_bound_both_readers": max(
                                  min(x["fidelity_intervals"][s][0] for x in (a, b)) for s in a["certified_phases"])})
        else:
            undecided.append(lot)
    return {"certified_groups": certified, "aligned_only": aligned, "no_resolved_group": quiet,
            "undecided": undecided}, findings


def catalogue(data):
    """Use only detector archives when deciding the entries in the new surveys."""
    single, local_findings = local_entries(data["local_survey"])
    joint, _ = joint_entries(data["joined_survey"])
    shapes = json.loads((HERE.parent / "catalogue.json").read_text())
    field = json.loads((HERE.parents[1] / "mamenas_visser/defect_field.json").read_text())
    known = observer_histories.catalogue_entries(json.loads(observer_histories.RECEIPT.read_text()))
    phase_groups = known["groups_in_these_supplied_lots"]
    native, routed = field["real_space"]["panels"]
    particle = json.loads((HERE.parent / "particle_search/records.json").read_text())
    feedback = particle["scalar_and_feedback"]["changed_real_source_with_rebooked_contrast"]
    entries = []
    for name in ("sector excess", "sector vacancy", "within-sector excitation"):
        lots = single["stable_lots_by_entry"].get(name, [])
        if lots:
            final = [lab[-1] for lot in lots for lab in local_findings[lot].values()]
            entries.append({"entry": name, "support": "one retained port", "lots": lots,
                            "changes_in_sector_one_count": sorted({r["sector_change"] for r in final}),
                            "completed_bookings": [0, 150]})
    entries.extend([
        {"entry": "multiple sector defects", "support": "addresses in the terminal sector word",
         "two_defect_placements": sum(r["orientations"] for r in shapes["shapes"] if r["second_sector_ports"] == 2)},
        {"entry": "jointly entangled internal modes", "support": "identified from matched local trial records",
         "certified_port_counts": sorted({len(row["ports"]) for row in joint["certified_groups"]}),
         "completed_bookings": 37},
        {"entry": "travelling field excitation", "support": "distant receiver on a supplied coherent spatial route",
         "distant_counts_native_and_routed": [panel["readings"][0]["counts"][1] for panel in (native, routed)],
         "trials_per_arm": field["shots_per_field_bank"]},
    ])
    return {
        "entries": entries,
        "single_port_records": single,
        "polarization": {"blind_lots": sum(len(g["anonymous_lots"]) for g in phase_groups),
                         "resolved_groups_including_empty": len(phase_groups), "resolution": known["resolution"]},
        "sharp_sector_patterns": {"words": shapes["sharp_cell"]["total_words"], "shapes": len(shapes["shapes"]),
                                  "shapes_by_number_of_ones": shapes["sharp_cell"]["shape_counts_by_second_sector_ports"],
                                  "two_mark_shapes": [{k: row[k] for k in ("word", "orientations", "unlike_seams")}
                                                     for row in shapes["shapes"] if row["second_sector_ports"] == 2]},
        "joined_internal_records": joint,
        "field_track": {"native_distant_arrivals": native["readings"][0]["counts"][1],
                        "with_supplied_spatial_transfers": routed["readings"][0]["counts"][1],
                        "trials_per_arm": field["shots_per_field_bank"], "accepted_ticks": 1},
        "signal_via_a_changed_public_booking": [{"squared_contrast": r["phi"], "returns": r["receiver_return"]["yes"],
                                                "trials": r["receiver_return"]["yes"] + r["receiver_return"]["no"]}
                                               for r in feedback],
        "standard_model_names": dict(Counter(r["status"] for r in particle["species"])),
    }


def lookup(data, lot):
    lot = lot.upper()
    singles, groups = data["local_survey"], data["joined_survey"]
    if lot in singles["archives"]:
        readings = local.read_archives({**singles, "archives": {lot: singles["archives"][lot]}})[lot]
        survey = singles
    elif lot in groups["archives"]:
        readings = [collective.certify(lab, groups["radius"]) for lab in groups["archives"][lot]]
        survey = groups
    else:
        raise ValueError("unknown lot; use a lot identifier from the catalogue")
    return {"lot": lot, "observers": readings, "source_after_unblinding": survey["source_key"][lot]}


def run():
    single_seed, joint_seed = np.random.SeedSequence(SEED).spawn(2)
    data = {"schema": "oph.mamenas_visser.observer_catalogue.v1", "seed": SEED,
            "single_cell_ports": 12, "simultaneous_confidence_for_new_surveys": .99,
            "local_survey": local.run(np.random.default_rng(single_seed)),
            "joined_survey": collective.run(np.random.default_rng(joint_seed))}
    return {**data, "catalogue": catalogue(data)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--write", action="store_true")
    modes.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if not (args.write or args.check):
        print(json.dumps(catalogue(json.loads(RECEIPT.read_text())), indent=2))
        return
    data = json.dumps(run(), indent=1, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(data)
    elif RECEIPT.read_text() != data:
        raise SystemExit("the observer catalogue differs from the replay")
    else:
        print("The local scans, joined detector histories and catalogue reproduce.")


if __name__ == "__main__":
    main()
