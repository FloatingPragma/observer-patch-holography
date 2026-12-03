"""Test the empty receiver on the registered six-edge Level 202 field chart."""

import argparse
from fractions import Fraction
from itertools import product
import json
from pathlib import Path

from ....electric import CHARGE_THIRDS, ElectricField, repair_terms, swap_term
from ...row_09.field_source_threshold import closed_loop, optics, pulse, study


OUT = Path(__file__).with_name("native.json")
WEAK = (0, 0, 0, 0, 1, 1, 2)
COLOUR = (0, 1, 1, 1, 0, 0, 0)
INCOMING = (0, Fraction(-5, 2), Fraction(7, 3), 2**20)
LOOP_FLUX_IN_E = (0, -1, 1, 2**20)
STEPS = 64


def check(condition, message):
    if not condition:
        raise ValueError(message)


def material_support():
    strict_or_quiet = 0
    booked = 0
    for incoming, (left, right) in product(INCOMING, product(range(7), repeat=2)):
        branches = repair_terms(left, right, incoming)
        exchanged = swap_term(left, right, incoming)
        for term in (*branches, exchanged):
            for inventory in (CHARGE_THIRDS, WEAK, COLOUR):
                check(
                    inventory[left] + inventory[right]
                    == inventory[term.left] + inventory[term.right],
                    "A native branch changes a closed material inventory",
                )
            check(
                term.flux - incoming == CHARGE_THIRDS[term.left] - CHARGE_THIRDS[left],
                "Wrong native electric current",
            )
        strict_or_quiet += len(branches)
        booked += 1
    return {
        "incoming_fluxes_in_thirds": [str(value) for value in INCOMING],
        "completed_repair_terms_checked": strict_or_quiet,
        "booked_swap_terms_checked": booked,
    }


def vacant_run(loop, amplitude):
    seams = closed_loop(loop)
    field = ElectricField(seams, {edge: 3 * amplitude for edge in seams}, faces=[loop])
    magnetic = Fraction(0)
    energy0 = optics(field, seams, loop, magnetic)
    comparisons = 0
    for _ in range(STEPS):
        magnetic = pulse(field, seams, loop, magnetic)
        for left, right in seams:
            before = field.read(left, right)
            terms = (*repair_terms(0, 0, before), swap_term(0, 0, before))
            check(len(terms) == 2, "Vacancy comparison has more than one repair branch")
            for term in terms:
                check(
                    term.left == term.right == 0 and term.flux == before,
                    "Empty face put material in an observer's receiver",
                )
                field.apply_term(left, right, term)
                comparisons += 1
    check(
        all(field.enclosed([site]) == 0 for site in loop),
        "Blank changed its charge budget",
    )
    check(
        optics(field, seams, loop, magnetic) == energy0,
        "The blank absorbed field energy",
    )
    return {
        "incoming_rim_flux_in_e": amplitude,
        "observed_field_energy_initial_and_final": str(energy0),
        "field_steps": STEPS,
        "completed_material_comparisons": comparisons,
        "occupied_receiver_outcomes": 0,
    }


def run():
    source = study()
    return {
        "run": source["run"],
        "camera_sha256": source["camera_sha256"],
        "offsets_source_partner_receiver_loaded_probe": source[
            "matched_source_offsets"
        ],
        "native_face": source["loop"],
        "field_energy_unit": source["energy_unit"],
        "support": material_support(),
        "empty_receiver_comparisons": [
            vacant_run(source["loop"], value) for value in LOOP_FLUX_IN_E
        ],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    options = parser.parse_args()
    result = json.dumps(run(), indent=2) + "\n"
    if options.verify:
        check(result == OUT.read_text(), "Native vacuum-reference evidence changed")
    else:
        print(result, end="")
