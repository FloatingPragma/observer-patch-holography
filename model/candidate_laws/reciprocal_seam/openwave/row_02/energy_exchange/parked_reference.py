"""Replay three parked-bank comparisons and check which energies their records fix."""

import argparse
import json
from pathlib import Path

import sympy as sp

from .parked_absorber import absorber_study
from .parked_clock_response import clock_response_study
from .parked_conjugates import conjugate_study


RECEIPT = Path(__file__).with_name("parked-reference.json")


def reading_rank():
    """Each row describes a measured difference or sum at the parked reference."""
    columns = ["source_open", "source_parked", "bank_open", "bank_parked", "donor_hole_parked"]
    rows = {
        "source_switch": [1, -1, 0, 0, 0],
        "bank_switch": [0, 0, 1, -1, 0],
        "delivery_open_to_open": [1, 0, -1, 0, 0],
        "parked_absorber_minus_parked_donor": [0, 1, 0, -1, 0],
        "parked_particle_plus_hole": [0, 0, 0, 1, 1],
        "clock_rate_response_to_loading_energies": [0, 0, 0, 0, 0],
    }
    # The matched contact-on pair adds the independently read switch
    # contributions to the parked particle-plus-hole reading.
    response = sp.Matrix(list(rows.values()))
    translation = sp.Matrix([1, 1, 1, 1, -1])
    assert response.nullspace() == [-translation]
    # These two proposed premises each break the ambiguity on their own.
    extra_rows = {"independent_parked_bank_energy": [0, 0, 0, 1, 0],
                  "particle_minus_hole_on_same_reference": [0, 0, 0, 1, -1]}
    ranks = {label: response.col_join(sp.Matrix([row])).rank() for label, row in extra_rows.items()}
    assert all(rank == len(columns) for rank in ranks.values())
    return {"energy_columns": columns, "reading_coefficients": rows,
            "exact_rank": response.rank(), "invisible_translation": list(map(int, translation)),
            "rank_if_additional_premise_is_measured": ranks}


def study(archive):
    absorber = absorber_study(archive)
    clock = clock_response_study(archive)
    pair = conjugate_study(archive)
    assert absorber["source"] == pair["source"]
    for key in ("release", "run", "manifest_sha256"):
        assert clock[key] == absorber["source"][key]
    assert absorber["parked_donor"] == clock["bank"] == pair["receiver_rail"][0]
    assert absorber["absorber_owner"] == pair["donor_rail"][0] == absorber["source"]["source_partner"][0]
    return {"source": absorber.pop("source"), "parked_receiver": clock["bank"],
            "absorption": absorber, "clocks": clock, "particle_and_hole": pair,
            "joint_reading_rank": reading_rank()}


def recorded(value):
    if isinstance(value, dict):
        return {key: recorded(item) for key, item in value.items()}
    if isinstance(value, (tuple, list)):
        return [recorded(item) for item in value]
    # Keep sampling counts exact and tolerate platform roundoff in eigensolvers.
    return round(float(value), 9) if isinstance(value, float) else value


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", help="Authenticate the enrolled geometry and stock records on disk")
    parser.add_argument("--verify", action="store_true", help="Compare the replay with the saved receipt")
    args = parser.parse_args()
    result = recorded(study(args.archive))
    if args.verify:
        if result != json.loads(RECEIPT.read_bytes()):
            raise ValueError("Parked-bank observer records or energy identifiability changed")
        print("Verified absorber, clocks, particle–hole records and the common energy ambiguity.")
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
