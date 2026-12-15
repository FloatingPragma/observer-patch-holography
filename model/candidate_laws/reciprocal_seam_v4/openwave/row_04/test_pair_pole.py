"""Direct free-pair comparison and Gaussian-integer certificate of the real overlaps."""

import json
from fractions import Fraction
from itertools import combinations, product

import numpy as np
import pytest

from . import pair_pole as pole


def mul(x, y):
    a, b = x
    c, d = y
    return a * c - b * d, a * d + b * c


def launch(i, j):
    """Common denominator 325^13 * 7 * 65 for the positive 5/4 launch."""
    q = i + j - 1
    d = i // 2 - 1
    e = j // 2 - i // 2
    out = (q * (60 - q) * 325 ** (13 - d - e), 0)
    for z in [(-315, 80)] * d + [(21, 168)] * e:
        out = mul(out, z)
    out = mul(out, (3, 4) if i % 2 else (7, 0))
    return mul(out, (21, 12) if j % 2 else (65, 0))


def layer(words, first, parity):
    """Each amplitude gains a common denominator of four on this layer."""
    out = {}
    for (i, j), val in words.items():
        h = i + 1 - 2 * ((i - first) % 2)
        k = j + 1 - 2 * ((j - first) % 2)
        if h == j:
            rows = [(i, j, (4, 0) if parity == 1 else (0, -4))]
        else:
            rows = [(i, j, (0, -2)), (i, k, (2, 0)), (h, j, (2, 0)), (h, k, (0, 2))]
        for a, b, m in rows:
            assert 0 <= a < b < 32
            x, y = mul(val, m)
            u, v = out.get((a, b), (0, 0))
            out[a, b] = x + u, y + v
    return out


def inner(left, right):
    total = 0
    for k, (a, b) in left.items():
        c, d = right.get(k, (0, 0))
        total += a * c + b * d
    return total


def test_integer_certificate():
    records = pole.report()["launches"]
    w = {(i, j): launch(i, j) for i, j in combinations(range(2, 30), 2)}
    norm = inner(w, w)
    shift = {(i + 2, j + 2): u for (i, j), u in w.items()}
    c = Fraction(inner(w, shift), norm)
    for sign, row in zip([1, -1], records[:2], strict=True):
        end = layer(layer(w, 0, sign), 1, sign)
        assert inner(end, end) == 256 * norm
        t = Fraction(inner(w, end), 16 * norm)
        excess = t - Fraction(11, 6) - 5 * c / 4
        assert row["shift_bright"] == pytest.approx(float((1 + c) / 2), abs=1e-12)
        assert row["sweep_bright"] == pytest.approx(float((1 + t) / 2), abs=1e-12)
        if sign == 1:
            assert Fraction(17345, 10**6) < excess < Fraction(17346, 10**6)
        else:
            assert excess < Fraction(-48, 100)


def test_free_control_and_local_support():
    # Independent one-body half-steps. Check all ordered columns of a small guide.
    n = 10
    order = list(combinations(range(n), 2))
    s = pole.path(n)
    words = np.array([[w.index(k) for k in [2, 3]] for w in s.words])
    ix = [np.flatnonzero((words == ij).all(1))[0] for ij in order]
    rev = [np.flatnonzero((words == ij[::-1]).all(1))[0] for ij in order]

    def sweep(first, parity):
        r = np.eye(len(words))[:, ix] + parity * np.eye(len(words))[:, rev]
        f = np.eye(n, dtype=complex)
        for layer in [first, 1 - first]:
            for k in s.layers[layer]:
                i, j = s.edges[k]
                r = pole.probe.A * r + pole.probe.B * r[s.swaps[k]]
                f[[i, j]] = pole.probe.A * f[[i, j]] + pole.probe.B * f[[j, i]]
        return r[ix], f

    for first in [0, 1]:
        u, _ = sweep(first, 1)
        free, f = sweep(first, -1)
        for (i, j), (a, b) in product(order, repeat=2):
            r, c = order.index((i, j)), order.index((a, b))
            assert free[r, c] == f[i, a] * f[j, b] - f[i, b] * f[j, a]
            if max(j - i, b - a) > 3:
                assert free[r, c] == u[r, c]
        assert np.linalg.norm(u - free, 2) == pytest.approx(np.sqrt(2))


def test_local_predictions_and_packet_controls():
    d = json.loads(pole.OUT.read_bytes())
    current = pole.report()
    for old, new in zip(d["launches"], current["launches"], strict=True):
        for key, val in new.items():
            assert old[key] == pytest.approx(val, abs=1e-12)
    for key in ("taps_10_11", "taps_12_13"):
        assert d["local"][key] == current["local"][key]
    local = current["local"]
    assert 0.054 < local["free_floor"] - local["pair_angle"] < 0.055
    x, y = [
        np.array([complex(*v) for v in local[k]]) for k in ("taps_10_11", "taps_12_13")
    ]
    np.testing.assert_allclose(y / x, (-4 + 3j) / 5, atol=2e-12, rtol=0)
    np.testing.assert_allclose(
        x / x[0], ((4 - 3j) / 5) ** np.array([0, 1, 3]), atol=2e-12, rtol=0
    )
    a, b, c = current["launches"]
    assert a["close"][:3] == pytest.approx(b["close"][:3])
    assert min(a["close"]) > 0.827 and b["close"][-1] < 0.272
    assert a["close"] == pytest.approx(c["close"])
    assert a["centre_cells"][-1] - a["centre_cells"][0] > 1.32
    assert c["centre_cells"][-1] - c["centre_cells"][0] < -1.32
