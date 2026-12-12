"""Test the enclosure without relying on the two-operator Chebyshev derivation."""

from fractions import Fraction as Q
import json
from math import comb, pi
import numpy as np
from scipy.sparse import csr_matrix
from . import filter as f


def test_record():
    assert f.record() == json.loads((f.HERE / "filter.json").read_bytes())


def test_direct_polynomial():
    _, _, n, _, _, _, _, g = f.mv.geometry()
    triples = [
        (i, j, v / (3 * n[i])) for i, row in enumerate(g) for j, v in row.items()
    ]
    rows, cols, data = zip(*triples)
    z = csr_matrix((data, (rows, cols)), shape=(len(g), len(g)))
    for p in json.loads((f.HERE / "filter.json").read_bytes())["panels"]:
        i = p["face"]
        v = np.zeros(len(g))
        v[i] = 1
        for _ in range(3):
            v = z @ v
        vals = {}
        for k in range(1, 129):
            v = v - z @ v
            if k in (16, 32, 64, 128):
                vals[k] = 8 * pi * comb(k + 4, 4) * v[i]
        for m in f.paired.WINDOWS:
            a = ((2 * m + 5) * vals[2 * m] - (m + 5) * vals[m]) / (2 * m)
            low, high = p["window_billionths"][str(m)]
            assert low < f.SCALE * a < high


def test_ring_and_exterior():
    # Two seams per neighbour, two folded. The resulting spectral radius is ≤ 8.
    # An exactly evaluated finite completion with a central aperture.
    for size in (9, 16):
        g = [{i: 4, (i + 1) % size: -2, (i - 1) % size: -2} for i in range(size)]
        aperture = [{j: v for j, v in g[i].items() if j < 7} for i in range(7)]
        whole, zero, _ = f.block(g, [6] * size, 3)
        assert not any(zero)
        approx, bounds, beta = f.block(aperture, [6] * 7, 3)
        assert beta[2] == 0 < beta[3]
        assert whole[:8] == approx[:8] and whole[8] > approx[8]
        assert 0 < bounds[8] < 2 and all(
            abs(x - y) <= e for x, y, e in zip(whole, approx, bounds, strict=True)
        )
        for m in f.paired.WINDOWS:
            exact = f.block(g, [6] * size, 3, 2 * m + 3)[0]
            value = sum(
                c * x for c, x in zip(f.paired.paired(m, Q(1)), exact, strict=True)
            )
            lo, hi = f.enclose(approx, bounds, m)
            assert lo <= float(value) * pi * f.SCALE <= hi


def test_without_triangle_bound():
    # A ring with three seams per neighbour would have spectral radius 12.
    # Its diagonal Chebyshev moments flag the violation of the assumed support.
    import pytest

    ring = [{i: 6, (i + 1) % 16: -3, (i - 1) % 16: -3} for i in range(16)]
    with pytest.raises(AssertionError):
        f.block(ring, [6] * 16, 3)
