"""Conditional placement using the private bit on the preceding strict contact."""

from fractions import Fraction as F
import json
from pathlib import Path

from ... import source
from ...dynamics import CHARGE_THIRDS, PHASE_DENOMINATOR, swap_term
from ....reciprocal_seam.electric import repair_terms

OUT = Path(__file__).with_suffix(".json")


def report():
    chart = source.check_chart()
    assert chart["contacts"] == [
        {"edge": [16, 12], "priority": 6},
        {"edge": [0, 16], "priority": 25},
    ]
    # Sorted by the two distinct records at 16. Preserve the relative sign.
    terms = sorted(repair_terms(0, 6, 3), key=lambda x: (x.collar, x.left))
    arms = [
        [
            (x.left, x.right, x.flux, F(x.amplitude))
            for x in terms
            if x.collar == (c, -2)
        ]
        for c in (0, 1)
    ]
    assert arms[0] == arms[1] == [(4, 5, 3, F(1, 2)), (5, 4, 0, F(-1, 2))]

    def compare(choice):
        rows = []
        for x in terms:
            (quiet,) = repair_terms(0, x.left, 3)
            assert quiet.collar is None and (quiet.left, quiet.right, quiet.flux) == (
                0,
                x.left,
                3,
            )
            y = swap_term(0, x.left, 3) if choice(x) else quiet
            assert y.flux - 3 == CHARGE_THIRDS[y.left]
            assert x.flux - y.flux == CHARGE_THIRDS[y.right]
            rows.append([x.collar[0], x.left, x.flux, y.left, y.right, y.flux])
        mean = F(sum(row[-1] ** 2 - 9 for row in rows), 4 * PHASE_DENOMINATOR)
        return dict(rows=rows, mean_electric_change=str(mean))

    return dict(
        source=chart,
        columns="coin initial16 A final0 final16 B",
        row_probability="1/4",
        collar=compare(lambda x: x.collar[0] == 1),
        flux=compare(lambda x: x.flux == 3),
        refused=compare(lambda x: False),
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
