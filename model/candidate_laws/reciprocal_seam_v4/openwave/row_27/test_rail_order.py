"""First-post-booking contrasts and order reversal on both receiver clocks."""

import json
from math import sqrt

from . import rail_order as r


def test_paired_readings():
    data = json.loads(r.OUT.read_text())
    assert data == json.loads(json.dumps(r.report()))
    assert data["post_booking"] == {
        "AJ-EF": ["1/18", "11/162", "7/243"],
        "AJ-BK": ["0", "1/54", "71/1458"],
        "DL-EF": ["0", "2/27", "142/729"],
        "DL-BK": ["4/9", "40/81", "74/729"],
    }
    _, responses = r.response()
    for receiver, early, late in [("EF", "AJ", "DL"), ("BK", "DL", "AJ")]:
        first = responses[early, receiver]
        second = responses[late, receiver]
        # At either edge of the declared independent contrast error.
        for shift in (-0.009, 0.009):
            assert abs(first[0] + shift) > 1 / 108
            assert abs(second[0] + shift) < 1 / 108
            assert abs(second[1] + shift) > 1 / 108


def test_parent_positions_and_range_control():
    u = sqrt((1 + 1 / sqrt(5)) / 2)
    v = sqrt(1 - u * u)

    def sq(i, j, z):
        return (u * (i - z * j)) ** 2 + (v * (i % 2 - z * (j % 2))) ** 2

    assert 2 * u - 1 > 0.70
    assert 2 * u < sqrt(3) * (1 + sqrt(5)) * u / 2
    for z in (0, 0.5, 1):
        assert abs(sq(1, 5, z) - sq(4, 5, z) - (16 * u * u - 1) * (2 * z - 1)) < 1e-12
        assert (
            abs(sq(4, 2, z) - sq(1, 2, z) - (16 * u * u - 1 - 12 * z * u * u)) < 1e-12
        )
    assert sq(4, 5, 0.5) < sq(0, 5, 1) / 4
