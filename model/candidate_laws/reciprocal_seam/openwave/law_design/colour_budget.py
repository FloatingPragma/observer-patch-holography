"""Check colour-number selection rules on the actual seven-level seam code."""

import json
from collections import defaultdict
from fractions import Fraction
from itertools import product

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term
from model.experiments.joined_seam.replay import LOADS, PORT_CHARGES


COLOUR_LEVELS = frozenset((1, 2, 3))


def budgets(word):
    return (sum(CHARGE_THIRDS[i] for i in word), sum(LOADS[i] for i in word),
            sum(PORT_CHARGES[i] for i in word), sum(i in COLOUR_LEVELS for i in word))


def audit():
    levels = range(len(CHARGE_THIRDS))
    table = [budgets((i,)) for i in levels]
    # The adjacent formal proof uses these seven labels in this order.
    assert table == [(0, 0, 0, 0)] + [(1, 1, 2, 1)] * 3 + [
        (0, 1, -3, 0), (-3, 1, -3, 0), (-3, 2, -6, 0)]
    assert all(central == 5 * colour - 3 * load for _, load, central, colour in table)

    fractional_primary_inputs = 0
    fractional_booked_inputs = 0
    fixed_colour_columns = 0
    for left, right in product(levels, repeat=2):
        incoming = budgets((left, right))
        repaired = repair_terms(left, right)
        exchanged = swap_term(left, right)
        for term in (*repaired, exchanged):
            assert budgets((term.left, term.right)) == incoming
            assert term.flux - term.prior_flux == CHARGE_THIRDS[term.left] - CHARGE_THIRDS[left]
        if left in COLOUR_LEVELS or right in COLOUR_LEVELS:
            term, = repaired
            assert (term.left, term.right, term.flux, term.amplitude, term.collar) == (
                left, right, term.prior_flux, 1, None)
            fixed_colour_columns += 1
        fractional_primary_inputs += any(term.flux % 3 for term in repaired)
        fractional_booked_inputs += bool(exchanged.flux % 3)
    assert fractional_primary_inputs == 0
    assert fractional_booked_inputs == 24
    assert fixed_colour_columns == 33

    # On a product |a,b>, the swap expectation is the Kronecker delta.
    # The odd exchange projector (I - Swap)/2 has the following response.
    odd_probabilities = {(a, b): Fraction(int(a != b), 2)
                         for a, b in product(COLOUR_LEVELS, repeat=2)}
    uniform_odd = sum(odd_probabilities.values()) / len(odd_probabilities)
    assert uniform_odd == Fraction(1, 3)

    by_arity = []
    for arity in range(1, 5):
        by_charge = defaultdict(set)
        by_charge_load = defaultdict(set)
        for word in product(levels, repeat=arity):
            charge, load, _, colour = budgets(word)
            by_charge[charge].add(colour)
            by_charge_load[charge, load].add(colour)
        mixed_charge = sorted(q for q, counts in by_charge.items() if len(counts) > 1)
        mixed_charge_load = sorted(key for key, counts in by_charge_load.items() if len(counts) > 1)
        assert mixed_charge == ([0] if arity == 4 else [])
        assert mixed_charge_load == ([(0, 4)] if arity == 4 else [])
        by_arity.append({"ports": arity, "ordered_words": len(levels) ** arity,
                         "electric_blocks_mixing_colour_counts": mixed_charge,
                         "electric_and_load_blocks_mixing_colour_counts": mixed_charge_load})

    before = budgets((4, 4, 4, 4))
    after = budgets((1, 2, 3, 5))
    assert before == (0, 4, -12, 0) and after == (0, 4, 3, 3)
    return {"budget_order": ["electric_thirds", "load", "central", "colour_count"],
            "seven_local_readings": table, "ordered_seam_inputs": len(levels) ** 2,
            "primary_inputs_transferring_a_noninteger_e": fractional_primary_inputs,
            "booked_swap_inputs_transferring_a_noninteger_e": fractional_booked_inputs,
            "primary_identity_columns_touching_colour": fixed_colour_columns,
            "odd_probability_on_two_independent_uniform_colours": str(uniform_odd),
            "all_words": by_arity, "four_port_witness": {"before": before, "after": after}}


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2))
