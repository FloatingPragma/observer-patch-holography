"""Fair placement after a supplied sign read versus an isolated v4 release."""

from fractions import Fraction
from itertools import product
import json
from pathlib import Path

import numpy as np

from ... import source
from ...dynamics import CHARGE_THIRDS, PHASE_DENOMINATOR, RATE, Sector
from ....reciprocal_seam.electric import DOUBLE, repair_terms, swap_term

OUT = Path(__file__).with_suffix(".json")
LOAD = (0, 1, 1, 1, 1, 1, 2)
ODD = [(a, b) for a, b in product(range(7), repeat=2) if (LOAD[a] + LOAD[b]) % 2]


def orbit(a, b, e):
    """Use both labelled orders, retaining the electric shift in the exchange."""
    (start,) = repair_terms(a, b, e)
    assert (start.left, start.right, start.flux) == (a, b, e)
    moved = swap_term(a, b, e)
    words = [(a, b, e), (moved.left, moved.right, moved.flux)]
    swap = np.zeros((2, 2), dtype=int)
    for i, word in enumerate(words):
        end = swap_term(*word)
        swap[words.index((end.left, end.right, end.flux)), i] = 1
    return words, swap


def free(a, b, e):
    pair = Sector(((0, 16),), {0: a, 16: b}, (e,))
    one = pair.evolve(1)
    return [
        float(abs(one[1]) ** 2),
        float(np.linalg.norm(one - one[pair.swaps[0]]) ** 2 / 4),
        float(abs(pair.evolve(2)[1]) ** 2),
    ]


def report():
    chart = source.check_chart()
    assert {"edge": [0, 16], "priority": 25} in chart["contacts"]
    costs = []
    for a, b in ODD:
        if LOAD[a] < LOAD[b]:
            continue
        words, _ = orbit(a, b, 0)
        j = words[1][2]
        assert j == CHARGE_THIRDS[b] - CHARGE_THIRDS[a]
        costs.append([a, b, j, str(Fraction(j * j, 2 * PHASE_DENOMINATOR))])
    # Both signs of the closest nonzero detuning for each charged class.
    probes = []
    for a, e in [(4, 0), (1, 0), (1, 1), (5, -1), (5, -2)]:
        p, odd, two = free(a, 0, e)
        probes.append([a, e, p, odd, two])
    return dict(
        source=chart,
        odd_inputs=len(ODD),
        release_inputs=sum(DOUBLE not in z for z in ODD),
        cost_columns="left right j fair_mean_change_at_E0_in_generator_units",
        costs_left_extra=costs,
        release_columns="single_at_0 E_0_to_16 hop1 minus1 hop2",
        releases=probes,
        g=RATE,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
