"""Exact comparison of two deliveries on the incoming station wires and at a third stop."""

from fractions import Fraction as F

import numpy as np

from .test_material_rate import ORDER, PAIRS, SWAPS, delivered, turns


def launches(sign):
    """Integer numerators after the HY split. Column seven omits an extra sqrt(2)."""
    x, y = delivered()
    x, y = (
        np.column_stack((x, x[:, 5] - sign * y[:, 3])),
        np.column_stack((y, y[:, 5] + sign * x[:, 3])),
    )
    # Columns centre d,b,z then plus d,b,z then plus (z + sign*i*d)/sqrt(2).
    # Tickets out of 64, halved on the last column to cancel its extra norm.
    a = 8 + sign
    base = np.array([a, a, 32 - 2 * a] * 2 + [0])
    phase = base + [0, 0, 0, -7, 0, -7, 7]
    other = base + sign * np.array([7, 7, -14, -7, -7, 14, 0])
    rows = np.array([base, phase, other], dtype=object)
    assert rows.min() >= 0
    assert np.all(rows @ [1, 1, 1, 1, 1, 1, 2] == 64)
    assert (other[0], other[3]) == ((16, 2) if sign == 1 else (0, 14))
    return x, y, rows


def compare(columns, rows, count):
    """Return coherent and classical changes from loading alone."""
    return tuple(F((row - rows[0]) @ columns, 128 * 4**count) for row in rows[1:])


def test_incoming_pair_and_first_period_cost():
    for sign in (1, -1):
        x, y, rows = launches(sign)
        # Commute first CU before TH. The probe has split onto H and Y.
        a, b = turns(x, y, (6, 5))
        u, t = ([PAIRS.index((site, j)) for j in (8, 9)] for site in (6, 7))
        entries = (
            (a[u] ** 2 + b[u] ** 2).sum(0),
            (a[t] ** 2 + b[t] ** 2).sum(0),
            (a[u] * a[t] + b[u] * b[t]).sum(0),
            (a[u] * b[t] - b[u] * a[t]).sum(0),
        )
        for col, n in zip(entries, (-14, 0, 0, 7), strict=True):
            assert compare(col, rows, 61) == (F(sign * n, 512),) * 2
        prices = []
        for count, j in enumerate(ORDER, 59):
            # (I-S)^2 = 2(I-S). The electric term is common.
            norm = ((x - x[SWAPS[j]]) ** 2 + (y - y[SWAPS[j]]) ** 2).sum(0)
            changes = compare(norm, rows, count)
            prices.append([c / 2 for c in changes])
            if j == 1:  # BA
                assert prices[-1] == [F(sign * 7, 128), 0]
            x, y = turns(x, y, (j,))
        assert tuple(map(sum, zip(*prices, strict=True))) == (
            F(sign * 21, 512),
            F(-sign * 7, 256),
        )


def test_three_successive_misses():
    for sign in (1, -1):
        for seat, second, third in (
            (8, F(7, 1024), F(553, 524288)),
            (9, F(21, 8192), F(147, 131072)),
        ):
            x, y, rows = launches(sign)
            for n in range(1, 4):
                x, y = turns(x, y, ORDER)
                for k, pair in enumerate(PAIRS):
                    if seat in pair:
                        x[k] = y[k] = 0
                p, q = compare((x * x + y * y).sum(0), rows, 59 + 9 * n)
                if n <= 2:
                    assert p == q == (0 if n == 1 else sign * second)
                else:
                    assert p - q == sign * third
                    assert abs(p - q) > F(1, 1000)
