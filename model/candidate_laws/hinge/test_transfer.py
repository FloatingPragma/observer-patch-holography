"""Two first arrivals versus the separate late reconstruction on the same runs."""

import pytest

from .entropy_sector import SEEDS, observe, panel, slot


@pytest.mark.parametrize("seed", SEEDS)
def test_first_arrival_transfer(seed):
    readings = []
    for s, opening, signs, words in panel(seed):
        row = observe(s, opening, signs, words)
        q0, q1 = (int(words[0, i, 0]) for i in (0, 1))
        r0, r1 = (
            int(words[1, i, slot(s, i, j)]) for i, j in ((0, 1), (1, 0))
        )
        assert r0 % 3 == r1 % 3 == 0
        left, right = r0 // 3, r1 // 3
        j = (left - q0)**2 + (right - q1)**2
        reversed_end = (-left - q0)**2 + (right - q1)**2
        assert j == 2 * (q0**2 + q1**2)
        assert j - 16 * (q0 - 3) - 14 * (q1 - 3) == row["E"] - 174
        readings.append((j, row["E"], row["B"], reversed_end))
    for direction, expected in (
        ((1, 0, -1, -1, 0, 1), (4, 4, -4)),
        ((0, 1, -1, -1, 1, 0), (0, 0, 0)),
    ):
        response = tuple(
            sum(d*v for d, v in zip(direction, channel, strict=True))
            for channel in zip(*readings)
        )
        assert response[:3] == expected
        if expected[0]:
            assert response[3] != expected[0]
