"""Compare Reciprocal Seam's electric operations with the one-cell reference replay."""

from fractions import Fraction
import json

from model.candidate_laws.reciprocal_seam.electric import (
    CHARGE_THIRDS, ElectricField, repair_terms, swap_term,
)
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_DOWN, WEAK_UP

from ..regional_moments import calibrated_turns
from .measure import DONOR, H, HOME, MOVE_AT, OUT, TIME, carrier, run_arm, source


def verify():
    edges, faces, divergence, curl, release, compensator, (remote, distance), _ = carrier()
    _, _, calibrated_charge = calibrated_turns()
    assert tuple(calibrated_charge) == CHARGE_THIRDS
    charge, current, _ = source(calibrated_charge)
    prepared_charge = [Fraction(0)] * len(divergence)
    prepared_charge[DONOR], prepared_charge[compensator] = charge[DOUBLE], Fraction(1)

    held_records = {}
    seam_checks = budget_checks = 0
    for name, home_stock, moved, with_curl in (
        ("charged_parked", WEAK_DOWN, False, True),
        ("neutral_at_home", WEAK_UP, False, True),
        ("charged_moved", WEAK_DOWN, True, True),
        ("charged_curl_off", WEAK_DOWN, False, False),
        ("neutral_curl_off", WEAK_UP, False, False),
    ):
        formation = current["charge_at_home" if home_stock == WEAK_DOWN else "charge_at_donor"]
        events = {1: (DONOR, HOME, formation)}
        if moved:
            events[MOVE_AT] = (HOME, release, current["exchange_home_to_release"])
        expected = run_arm(events, edges, divergence, curl, compensator, with_curl, prepared_charge)

        field = ElectricField(edges, {(DONOR, compensator): -3}, faces=faces)
        held_records[name] = {}
        for tick in range(max(TIME) + 1):
            if tick and with_curl:
                field.step(H)
            if tick == 1:
                born = repair_terms(DOUBLE, VACANT, field.read(DONOR, HOME))
                selected = [term for term in born if term.right == home_stock]
                assert len({term.flux for term in selected}) == 1
                field.apply_term(DONOR, HOME, selected[0])
            if moved and tick == MOVE_AT:
                exchange = swap_term(home_stock, WEAK_UP, field.read(HOME, release))
                field.apply_term(HOME, release, exchange)
            if tick in expected:
                records = tuple(Fraction(field.read(a, b), 3) for a, b in edges)
                budgets = tuple(Fraction(q, 3) for _, q in sorted(field.divergence().items()))
                assert (records, budgets) == expected[tick], (name, tick)
                held_records[name][tick] = records[remote]
                seam_checks += len(records)
                budget_checks += len(budgets)

    charged, neutral = held_records["charged_parked"], held_records["neutral_at_home"]
    first = min(tick for tick in TIME if charged[tick] != neutral[tick])
    assert first == distance + 1
    curl_off = held_records["charged_curl_off"][first] - held_records["neutral_curl_off"][first]
    assert curl_off == 0
    contrast = charged[first] - neutral[first]
    stored = json.loads(OUT.read_text())["observer_records"]["held_receiver"]
    assert tuple(stored["seam"]) == edges[remote] and stored["first_step_tested"] == first
    assert Fraction(stored["exact_source_contrast"]) == contrast
    return {"checked_arms": list(held_records), "checked_steps": TIME,
            "seam_values_compared": seam_checks, "charge_budgets_compared": budget_checks,
            "receiver_seam": edges[remote], "first_different_sampled_step": first,
            "exact_source_contrast_in_e": str(contrast), "curl_off_contrast_in_e": str(curl_off)}


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
