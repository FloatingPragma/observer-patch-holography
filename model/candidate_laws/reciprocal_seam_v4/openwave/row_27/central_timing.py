"""Receipt times of an otherwise absent third colour on the central parity pair."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
from ..row_26 import six_radii as s

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
BLOCK = 128
LIMIT = 4 + 8 * BLOCK
# Ordered positions of the fresh tag and the pre-existing marker.
WORDS = [(a, b) for a in range(6) for b in range(6) if a != b]
HIT = np.array([a == 5 for a, _ in WORDS])
RESIDENT = np.array([b == 5 for _, b in WORDS])
STOPS = (1, 3, 5, 7, 9, 11, 19, 141)


def swap(k):
    def exchange(i):
        return 2 * k + 1 - i if k <= i <= k + 1 else i

    return np.array([WORDS.index((exchange(i), exchange(j))) for i, j in WORDS])


ORDER = [swap(k) for k in (0, 2, 4, 1, 3)]


def missed(x, y, phase=False):
    """Five half exchanges. Omit a common phase, scale amplitudes by sqrt(32)."""
    for p in ORDER:
        x, y = x - y[p], y + x[p]
    hit = norm(x[HIT], y[HIT])
    x[HIT], y[HIT] = 0, 0
    if phase:
        x[RESIDENT], y[RESIDENT] = -y[RESIDENT], x[RESIDENT].copy()
    return x, y, hit


def norm(x, y):
    return int((x * x + y * y).sum())


def certify():
    x = np.eye(30, dtype=object)
    y = 0 * x
    for _ in range(BLOCK):
        x, y, _ = missed(x, y)
    bound = Fraction(norm(x, y), 32**BLOCK)
    assert bound < Fraction(1, 10)
    return (bound.numerator * UNIT + bound.denominator - 1) // bound.denominator


def rate(x, y):
    return (2 * x * UNIT + y) // (2 * y)


def seventh(monitored):
    """Real part of the count-seven effect, scaled by 4096 on successful launches."""
    x = np.eye(30, dtype=object)[:, :5]
    assert WORDS[:5] == [(0, k) for k in range(1, 6)]
    y = 0 * x
    for j in range(4):
        for perm in ORDER:
            x, y = x - y[perm], y + x[perm]
        if j == 2:
            assert np.array_equal(
                x[HIT].T @ x[HIT] + y[HIT].T @ y[HIT], np.eye(5) * 32**2
            )
            if monitored:
                x[HIT], y[HIT] = 0, 0
    g = x[HIT].T @ x[HIT] + y[HIT].T @ y[HIT]
    assert not (g % 256).any()
    g = g // 256
    dist = np.array([s.RING.index(j) for j in range(1, 6)])
    d = abs(dist[:, None] - dist[None, :])
    d = np.minimum(d, 6 - d)
    sums = [int(g[d == j].sum()) for j in range(4)]
    return dict(effect_4096=g.tolist(), by_distance=sums)


def histories(sign, phase):
    """Three unnormalized successful columns, each with factor 1/sqrt(6)."""
    x = np.zeros((30, 3), dtype=object)
    for j in range(3):
        x[WORDS.index((0, 5 - j)), j] = 1
        if j:
            x[WORDS.index((0, j)), j] = sign
    y = 0 * x
    scale = 1
    total = 0
    hits = []
    for k in range(1, LIMIT + 1):
        before = norm(x, y)
        x, y, h = missed(x, y, phase and k == 4)
        end = norm(x, y)
        assert h + end == 32 * before
        scale *= 32
        total = 32 * total + end
        count = 2 * k - 1
        if count in STOPS:
            hits.append([count, rate(h, 6 * scale), rate(5 * scale - end, 6 * scale)])
        if k == 3:
            assert h * 32 == 5 * scale
    assert 10**8 * end < 5 * scale
    return dict(
        first_and_cumulative=hits,
        random_check_survival=rate(total, LIMIT * 6 * scale),
        capped_mean_given_emission=rate(5 * scale + 2 * total, 5 * scale),
    )


def read():
    return dict(
        chart=s.chart(),
        emit=288,
        receive=480,
        unit=UNIT,
        checks=LIMIT,
        seventh=dict(first=seventh(True), free=seventh(False)),
        block=BLOCK,
        block_survival_upper=certify(),
        launch=rate(5, 6),
        trials={
            label: {
                case: histories(sign, pulse)
                for case, pulse in (("plain", False), ("phase_on_miss_7", True))
            }
            for label, sign in (("even", 1), ("odd", -1))
        },
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2) + "\n")
