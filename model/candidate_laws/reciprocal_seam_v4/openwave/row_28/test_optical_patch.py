"""Independent stable hyperbolic lengths and explicit receipt replay."""

from fractions import Fraction
from itertools import permutations
import json
import math

import numpy as np
import pytest

from . import optical_patch as op


def panel():
    p = json.loads(op.e.archive.PANEL.read_bytes())
    r = json.loads(op.e.RECORD.read_bytes())
    return p, r["receipts"], r["control"]["supplied_coordinates_milli"]


def test_endpoints():
    assert op.read() == json.loads(op.OUT.read_bytes())
    d = 3727
    k = 0.7 / d
    a, b = [
        span * k * (1 / math.tanh(k * d) + 1 / math.tanh(k * r))
        for r, span in ((1469, 3), (1468.5, 111))
    ]
    assert (
        math.sqrt(2 * a) + 2 * math.sqrt(b * (2 - b)) + k / (2 * math.tanh(k * 1467.5))
        < 0.9988
    )
    assert (1 + 1 / 6496) / math.cosh(0.7) < 0.797
    assert Fraction(op.read()["exclusion"]["trial_required_one_lt"]) < 1


def test_changed_record():
    p, rows, coords = panel()
    rows[1]["arrivals"][3] -= 1
    with pytest.raises(AssertionError):
        op.limits(p, rows)
    with pytest.raises(AssertionError):
        op.slack(p, rows, coords)


def length(u, v, rho):
    a, b = np.linalg.norm(u), np.linalg.norm(v)
    if min(a, b) == 0:
        return float(a + b)
    # Half-angle form of the hyperbolic cosine rule to avoid cancellation.
    h = math.sinh((a - b) / (2 * rho)) ** 2
    h += math.sinh(a / rho) * math.sinh(b / rho) * np.sum((u / a - v / b) ** 2) / 4
    return 2 * rho * math.asinh(math.sqrt(h))


@pytest.mark.parametrize("rho", [1e7, 1e8, 1e61])
def test_direct_receptions_with_equal_proper_ticks(rho):
    p, rows, coords = panel()
    pos = np.asarray(coords) / 1000
    clocks = [
        np.arange(t + 1) * math.cosh(np.linalg.norm(site) / rho)
        for t, site in zip(p["productive_ticks"] + [0, 0], pos, strict=True)
    ]
    missed = []
    for i, j in permutations(range(9), 2):
        first = np.searchsorted(clocks[j], clocks[i] + length(pos[i], pos[j], rho))
        if j >= 7:
            assert np.all(first == 1)
            continue
        delay = p["direct_records"][i][j] if i < 7 else rows[i - 7]["arrivals"][j]
        expected = np.minimum(len(clocks[j]), np.arange(len(clocks[i])) + delay)
        for n in np.flatnonzero(first != expected):
            missed.append((i, n, j, first[n], expected[n]))
    assert missed == [(8, 0, 3, 2938, 2939)]
