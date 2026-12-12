"""Uniform passive isolation bound with fixed stock counts on the restricted chart."""

from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, isqrt
import numpy as np


def bound(D):
    ground = 28 * (D * D.T)[:12, :12].inv()
    assert all(x.is_Integer and abs(x) < 1000 for x in ground)
    q = np.array(
        [
            [-3 if j in low else int(j in colour) for j in range(12)]
            for low in combinations(range(13), 2)
            for colour in combinations(sorted(set(range(13)) - set(low)), 6)
        ],
        dtype=np.int64,
    )
    prices = ((q @ np.array(ground, dtype=np.int64)) * q).sum(axis=1)
    assert len(prices) == 36036 and (prices.min(), prices.max()) == (188, 1288)
    scale = 10**12
    x, y = [isqrt(k * scale**2) for k in (128, 203)]
    # n≤6 enters, at most eight quanta can leave.
    assert F(13, 10) + 6 * F(238, 100) + F(1, 100000) < 9 * F(188, 100)
    margins = []
    for a, b in product(range(-6, 9), repeat=2):
        if not (a or b):
            continue
        # 1008 times the work difference, less the stationary integer.
        z = 168 * (a * x + b * y)
        j = max(-1100, min(1100, round(F(z, scale))))
        error = 168 * (abs(a) + abs(b))
        margins.append(F(abs(z - j * scale) - error, 1008 * scale))
    assert min(margins) > F(1, 100000)
    # Upper bound for both arms combined. Each additive energy is
    # bounded by twice the total quadratic work, including source width.
    tail = (
        8
        * (F(13, 10) + 7 * F(238, 100) + F(1, 100000))
        * F(18, 100) ** 7
        / factorial(7)
        * F(100, 97)
    )
    assert tail < F(1, 5000000)
    return {
        "placements": len(prices),
        "work_range_1008": [188, 1288],
        "width": "1/100000",
        "occupation_cut": 6,
        "additive_drift_bound": str(tail),
    }
