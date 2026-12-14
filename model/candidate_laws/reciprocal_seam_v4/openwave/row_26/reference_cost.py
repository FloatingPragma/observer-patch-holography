"""Which stationary reference can put two regional entropy readings on one cost?"""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq
from scipy.special import softmax
from sympy import Matrix

from . import branch_bounds as br

OUT = Path(__file__).with_suffix(".json")
GRID = 20
TAIL = 160
UNIT = 10**25
POWER = 20


def up(x):
    return -(-x.numerator // x.denominator)


def exp_bound(x):
    """UNIT times exp(x), enclosed by directed integer squarings."""
    z = x / (2**POWER)
    assert -1 < z < 1
    lo = int(UNIT * (1 + z))
    hi = up(UNIT / (1 - z))
    for _ in range(POWER):
        lo = lo * lo // UNIT
        hi = -((-hi * hi) // UNIT)
    return lo, hi


def prepare(data):
    B, xy, d = data["B"], data["xy"], data["ranks"]
    scale = data["scale"]
    assert data["error_units"] == 1 and scale == 10**9
    # The first four rows certify independence. Each determinant term
    # contains three uncertain factors in [0,1].
    det = Matrix(
        [[scale, row[0], x, y] for row, (x, y) in zip(B[:4], xy[:4], strict=True)]
    ).det()
    assert 100 * abs(int(det)) > 2 * scale**4 + 100 * 72 * scale**3
    assert d[-1] == 21 and B[-1] == [scale, 0, 0] and xy[-1] == [0, 0]
    rates = [(x + 6 * y) for x, y in xy]
    u = [(F(z - 7, 7 * scale), F(z + 7, 7 * scale)) for z in rates[:-1]] + [
        (F(0), F(0))
    ]
    lo = [[D * max(t - 1, 0) for t in row] for D, row in zip(d, B, strict=True)]
    hi = [[D * min(t + 1, scale) for t in row] for D, row in zip(d, B, strict=True)]
    lo[-1] = hi[-1] = [21 * scale, 0, 0]
    return u, lo, hi


def sums(w, b):
    return [
        sum(a * t for a, t in zip(w, col, strict=True)) for col in zip(*b, strict=True)
    ]


def nonnegative(data):
    u, lo, hi = prepare(data)
    lower = [exp_bound(-b / GRID)[0] for _, b in u]
    upper = [exp_bound(-a / GRID)[1] for a, _ in u]
    w = v = [UNIT] * len(u)
    worst = 0
    for _ in range(GRID * TAIL):
        w = [a * b // UNIT for a, b in zip(w, lower, strict=True)]
        S, _, H = sums(w, lo)
        _, L, _ = sums(v, hi)
        assert 5 * L < 4 * S
        numer = (5 * L) ** 11
        denom = (4 * S) ** 6 * (5 * H) ** 5
        assert numer < denom
        worst = max(worst, up(F(10000 * numer, denom)))
        v = [-((-a * b) // UNIT) for a, b in zip(v, upper, strict=True)]
    assert min(a for a, _ in u[:-1]) > F(99, 1000)
    assert sum(data["ranks"][:-1]) == 171
    assert u[6][1] < F(133, 1000) and lo[6][2] > 4 * data["scale"]
    assert 5 * 171 < 4 * 21 * 2 ** (99 * TAIL // 1000)
    assert (5 * 171) ** 11 < (4 * 21) ** 6 * (5 * 4) ** 5 * 2 ** (
        (11 * 99 - 5 * 133) * TAIL // 1000
    )
    return worst


def reversed_sign(data):
    u, lo, hi = prepare(data)

    def evaluate(t):
        low = [exp_bound(t * a)[0] for a, _ in u]
        high = [exp_bound(t * b)[1] for _, b in u]
        return sums(low, lo), sums(high, hi)

    # As the gain becomes more negative, the positive terms of
    # 5H-4S grow strictly faster than every negative term.
    for (a, b), left, right in zip(u, lo, hi, strict=True):
        if 5 * left[2] > 4 * right[0]:
            assert 100 * a > 41
        else:
            assert 5 * right[2] < 4 * left[0] and 4 * b < 1
    (s, _, h), (S, L, _) = evaluate(110)
    assert 5 * h > 4 * S
    assert (5 * L) ** 9 < (4 * s) ** 5 * (5 * h) ** 4
    (_, low, h), (S, _, H) = evaluate(140)
    assert 5 * h > 4 * S
    assert (5 * low) ** 11 > (4 * S) ** 6 * (5 * H) ** 5
    B = np.array(data["B"]) / data["scale"]
    z = np.array([0, (1 - 1 / np.sqrt(7)) / 2, (1 + 1 / np.sqrt(7)) / 2])
    d = np.array(data["ranks"])

    def weights(t):
        return softmax(np.log(d) - t * (B @ z))

    def fit(t):
        a, b, c = weights(t) @ B
        return np.log(0.8 * a / np.array([b, c])) / z[1:]

    t = brentq(lambda x: float(np.diff(fit(x))[0]), -140, -110)
    mu = fit(t)[0]
    return dict(
        bracket=[-140, -110],
        outer=round(t, 4),
        inner=round(mu, 5),
        radius_ratio=round((t / mu) ** 0.25, 5),
        min_population_exponent=int(np.floor(np.log10(min(weights(t))))),
    )


def read():
    data = br.read()
    return dict(
        calibration_sha256=sha256(br.OUT.read_bytes()).hexdigest(),
        width_denominator=GRID,
        tail=TAIL,
        intervals=GRID * TAIL,
        max_ratio_upper_1e4=nonnegative(data),
        opposite=reversed_sign(data),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
