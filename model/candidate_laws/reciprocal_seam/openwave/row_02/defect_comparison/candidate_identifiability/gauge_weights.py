"""Join the forced single-stock gauge weights to the seven metered original lower bookings."""

import argparse
from hashlib import sha256
import json
from math import expm1, isclose, log, sqrt
from pathlib import Path


HERE = Path(__file__).resolve().parent


def audit():
    inputs = {
        "tags": HERE / "results.json",
        "rims": HERE / "tagged-rims.json",
        "gauge": HERE.parents[3] / "particles/standard_model/gauge-mass-constraints.json",
    }
    tags, rims, gauge = [json.loads(path.read_bytes()) for path in inputs.values()]
    assert tags["law"] == "Reciprocal Seam v3"
    assert (gauge["visible_port_rank"], gauge["pair_commutators_checked"]) == (12, 66)
    assert (gauge["real_mass_parameters_one_copy_unbroken"],
            gauge["three_equivalent_families_real_mass_parameters_before_breaking"]) == (2, 18)
    characters = gauge["commissioned_hypercharge_character_readouts"]
    [lower] = [row for row in characters if row["occupation"] == [0, 0, 0, 0, 1]]
    assert (lower["Y"], lower["electric_charge"], lower["sixth_turn_character"]) == (-0.5, -1, 3)

    def key(row):
        return row["board"], tuple(row["source_partner_receiver_offsets"])

    rim_lookup = {key(row): row for row in rims["readings"]}
    readers = []
    gain = (4 - 2 * sqrt(3)) / 15
    for row in tags["same_route_replica_property_panels"]:
        if row["archived_branch"] != "lower":
            continue
        rim = rim_lookup[key(row)]
        assert rim["footprint"] == row["component_id"] and rim["incoming_byte"] == row["incoming_byte"]
        lo, hi = row["matched_replica_charge_interval_95_code_units"]
        assert lo < -1 < hi < 0
        trials = row["matched_replica_color_accepted"]
        assert row["matched_replica_color_dark"] == 0
        # The original family of 34 calibration/assay banks uses simultaneous,
        # two-sided 95% bounds. Keep that family when selecting seven banks later.
        upper_dark = -expm1(log(0.05 / (2 * 34)) / trials)
        upper_triplet = upper_dark / gain
        assert isclose(upper_triplet, row["matched_replica_code_triplet_weight_upper_95"], rel_tol=1e-8)
        readers.append({
            "board": row["board"], "footprint": row["component_id"],
            "source_partner_receiver": row["source_partner_receiver_offsets"],
            "matched_lower_charge_95": [lo, hi],
            "accepted_colour_trials": trials, "dark": 0,
            "triplet_fraction_upper_95_on_registered_meter": upper_triplet,
            "minimum_additive_charge_offset_to_include_zero_code_units": -hi,
            "largest_relative_dark_gain_for_pure_triplet_at_same_95_bound": upper_triplet,
        })
    assert len(readers) == len(rim_lookup) == 7
    return {
        "scope": "Reciprocal Seam v3 one-cell current and strict single-stock lower branch. Every original tag is retained.",
        "weights_on_registered_code": {"colour": "singlet", "weak_isospin": 0.5,
            "weak_third_component": lower["electric_charge"] - lower["Y"],
            "hypercharge": lower["Y"], "Q_code": lower["electric_charge"],
            "centre_character_mod_6": lower["sixth_turn_character"]},
        "indistinguishable_by_these_internal_weights": [
            "electron-family left charged component", "muon-family left charged component",
            "tau-family left charged component", "charged component of a conjugate scalar doublet"],
        "sensitivity_scope": "Offsets and multiplicative losses each vary one systematic at a time. They cannot test source misassignment, a changed code or the physical calibration.",
        "original_lower_bookings": readers,
        "inputs_sha256": {k: sha256(p.read_bytes()).hexdigest() for k, p in inputs.items()},
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    result = audit()
    if cli.parse_args().verify:
        assert result == json.loads((HERE / "gauge-weights.json").read_bytes())
        print("Verified seven gauge-weight joins and conditional calibration bounds.")
    else:
        print(json.dumps(result, indent=2))
