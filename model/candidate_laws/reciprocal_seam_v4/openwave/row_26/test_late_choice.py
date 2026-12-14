"""First shell, in exact multiples of ln 2. The earlier survey is fixed."""

from fractions import Fraction as F
import json
from pathlib import Path


def test_late_colour_choice():
    data = json.loads(Path(__file__).with_name("letter_cost.json").read_bytes())
    assert data["tickets"] == 2400 and data["used"][0] == 108
    assert {F(stops[3]["Q"]) for stops in data["release"].values()} == {3}
    ring = (0, 1, 3, 5, 4, 2)
    for name, step, sign, expected in (
        ("inner", 3, -1, F(1, 1600)),
        ("middle", 2, -1, F(1, 3200)),
        ("even_inner", 3, 1, F(-1, 1600)),
    ):
        # Each of six two-position launches contributes sign/12 to the
        # off-diagonal entry. Subtracting the dephased control cancels diagonals.
        pairs = [{i, ring[(k + step) % 6]} for k, i in enumerate(ring)]

        def coherence(i, j):
            return F(sign * pairs.count({i, j}), 12)

        # The first shell gives each centre 18 direct and 36 analysed tickets.
        # A half swap on 12 (34) averages the real 23 and 13 (24) terms.
        direct = -coherence(1, 2) - coherence(3, 4)
        analysed = -(2 * coherence(2, 3) + coherence(1, 3) + coherence(2, 4)) / 2
        # Odd-rate slope / 4 is the successor slope. Reference no/yes = 2.
        c = (18 * direct + 36 * analysed) / (4 * 2400)
        assert c == expected
        row = data["regional"][name][0]
        assert F(row["inside_slope_in_bits"]) == c
        prices = tuple(
            F(row[k]) / 3
            for k in (
                "recovered_Q_slope",
                "uniform_blank_Q_slope",
                "blank_same_Q_slope",
            )
        )
        assert prices == (-c, 0, 2 * c)
        # For any fixed survey, twice the largest error covers the diameter.
        # Its midpoint attains equality. Stationarity instead fixes it at -c.
        diameter = max(prices) - min(prices)
        assert diameter == 3 * abs(c)
        assert max(abs(x - c / 2) for x in prices) == diameter / 2
        assert max(abs(x + c) for x in prices) == 3 * abs(c)
