"""Replay the Mamenas-Visser particle comparisons or look up a particle and its controls."""
import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as mv
from model.experiments.mamenas_visser import defect_field

from . import assignments, colour_and_nucleons, receivers

HERE = Path(__file__).resolve().parent
ECHO = HERE.parents[1] / "interval_echo_defect_catalogue" / "particle_search"
INVENTORY = HERE.parents[2] / "evaluation" / "particles.json"
RECEIPT = HERE / "records.json"
SEED = 991307
CANONICAL = {"nue": "nu-e", "numu": "nu-mu", "nutau": "nu-tau", "gamma": "photon", "g": "gluon"}


def species():
    inventory = json.loads(INVENTORY.read_text())
    echo = json.loads((ECHO / "elementary_candidates.json").read_text())
    targets = {CANONICAL.get(row["id"], row["id"]): row for row in echo["candidates"]}
    rows = []
    for family in inventory["families"]:
        for key, name, distinction in family["types"]:
            target = targets.pop(key)
            rows.append({
                "id": key, "name": name, "family": family["name"], "particle": target["particle"],
                "partner": target["partner"], "SM_charge_in_e": target["SM_target_charge_in_e"],
                "SM_spin": target["SM_target_spin"], "status": "open",
                "mamenas_visser": inventory["observations"][mv.NAME][key]["note"],
                "field_or_detector_needed": family["criterion"] + " " + distinction,
                "interval_echo_comparison": target["best_guess"], "interval_echo_apparatus": target["apparatus"],
                **assignments.comparison(key),
            })
    if targets or len(rows) != 17:
        raise ValueError("particle inventories disagree")
    partners = [{"id": CANONICAL.get(item["family"], item["family"]), "name": item["label"],
                 "SM_charge_in_e": item["charge"], "aliases": item["aliases"]}
                for item in echo["charge_channels"]]
    return rows, partners, echo["gluon_basis"]


def run():
    rng = np.random.default_rng(SEED)
    rows, partners, gluons = species()
    original = json.loads((ECHO / "results.json").read_text())
    catalogue = json.loads((HERE.parent / "catalogue.json").read_text())
    field = json.loads(defect_field.RECEIPT.read_text())
    pair = catalogue["position_transfer"]
    trials = catalogue["shots_per_bank"]
    native, routed = field["real_space"]["panels"]
    return {
        "schema": "oph.n4_register.particle_search.v1", "law": mv.NAME, "seed": SEED,
        "shots_per_particle_bank": defect_field.SHOTS,
        "particle_properties": "https://pdg.lbl.gov/2026/listings/particle_properties.html",
        "charged_lepton_reference": original["PDG_source"],
        "field_comparison": {
            "source": "../../n4_register/defect_field.json",
            "one_tick_native_corner": native["readings"][0], "one_tick_routed_corner": routed["readings"][0],
            "field_shots": field["shots_per_field_bank"],
            "registered_defect_support": "Sharp sector exceptions retain their addresses; internal modes fit the supplied all-first-sector field encoding.",
        },
        "registered_address_comparison": {
            "seam": pair["ordered_seam"], "trials_per_law": trials,
            "native": pair["mamenas_visser_record"]["01"], "quarter_swap": pair["swap_control_record"]["01"],
            "interval_echo": pair["interval_echo_record"]["01"], "interval_echo_exposure": pair["interval_echo_addressed_exposure"],
        },
        "colour": receivers.singlet_records(rng),
        "spectroscopy": receivers.phase_lines(rng, original["rest_energy_ratio"]),
        "scalar_and_feedback": receivers.contrast_records(rng),
        "circular_transfer": receivers.conjugate_launches(rng),
        "sector_charge": receivers.sector_charge_records(rng),
        "clocked_internal_doublet": receivers.internal_doublet(np.random.default_rng(491754)),
        "species": rows, "conjugate_and_signed_channels": partners, "gluon_directions": gluons,
        "composite_candidates": assignments.nucleons(),
        "colour_and_nucleon_readings": colour_and_nucleons.run(),
    }


def lookup(result, query):
    needle = query.strip().casefold()
    for row in result.get("composite_candidates", []):
        short = row["id"][0]
        if needle in (row["id"], short):
            return row
        if needle in (row["partner"], f"anti-{row['id']}", f"{short}bar", f"{short}̄"):
            charge = "−1" if row["id"] == "proton" else "0"
            material = row["conjugate_candidate"]
            candidate = f"Antisymmetric face {material['sector_word_up_to_relabelling']} against the two-mark reference. The antimatter label requires an independent interaction."
            return {**row, "name": row["partner"].capitalize(), "particle": row["partner"].capitalize(),
                    "partner": row["name"], "selected_channel": row["partner"], "channel_SM_charge_in_e": charge,
                    "SM_charge_in_e": charge, "SM_valence_content": " ".join("anti-" + q for q in row["SM_valence_content"]),
                    "measured_material_charge": material["relative_material_charge"], "selected_material_reading": material,
                    "closest_tested_candidate": candidate, "selected_channel_candidate": candidate,
                    "nearest_alternative_or_exclusion": "The same released face has a different material label when compared with the one-mark reference.",
                    "field_or_detector_needed": "A baryon-sensitive reaction, calibrated electromagnetic response, spin one half and the conjugate bound mass on this preparation."}
    rows = {row["id"]: row for row in result["species"]}
    for item in result["conjugate_and_signed_channels"]:
        if needle in [form.casefold() for form in [item["name"], *item["aliases"]]]:
            row = rows[item["id"]]
            lead = row.get("closest_tested_candidate", row["mamenas_visser"])
            partner = row.get("conjugate_or_signed_reading", "")
            if item["id"] in ("u", "d", "s", "c", "b", "t") and partner:
                lead = "A constituent of the antisymmetric three-triplet face. " + partner
            elif item["id"] == "W":
                direction = "x to y" if item["name"] == "W⁺" else "y to x"
                lead = f"The {direction} transition on an accepted tick, with x defined as the lower tag. The electric sign is unmeasured."
            elif partner:
                lead = lead + " " + partner
            return {**row, "selected_channel": item["name"], "channel_SM_charge_in_e": item["SM_charge_in_e"],
                    "closest_tested_candidate": lead, "selected_channel_candidate": lead}
    if needle in result["gluon_directions"]:
        return {**rows["gluon"], "selected_component": needle, "direction": result["gluon_directions"][needle],
                "in_native_first_triplet_generator_span":
                    needle in result["colour"]["gell_mann_directions_in_real_rotation_algebra"]}
    for row in rows.values():
        if needle in (row["id"].casefold(), row["name"].casefold(), row["particle"].casefold()):
            return row
    alias = CANONICAL.get(needle)
    if alias:
        return rows[alias]
    raise ValueError(f"unknown particle or channel {query!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    action = parser.add_mutually_exclusive_group()
    action.add_argument("--write", action="store_true")
    action.add_argument("--check", action="store_true")
    action.add_argument("--particle", metavar="NAME")
    args = parser.parse_args()
    result = run()
    if args.particle is not None:
        try:
            result = lookup(result, args.particle)
        except ValueError as error:
            parser.error(str(error))
    text = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    if args.write:
        RECEIPT.write_text(text)
    elif args.check:
        if text != RECEIPT.read_text():
            raise SystemExit("the replay differs from records.json")
        print("The 17 elementary comparisons, both nucleons and their detector banks match the replay.")
    else:
        print(text, end="")


if __name__ == "__main__":
    main()
