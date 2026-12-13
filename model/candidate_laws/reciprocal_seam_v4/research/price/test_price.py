"""Independent checks on the old ambiguity and the changed comparison."""

from fractions import Fraction as F
import json
from itertools import product

import numpy as np
import pytest

from . import study as t
from ...charts import booked_generators, pulse


def test_old_inventory_and_motion():
    # Rows are M, Q, Y. Columns are C, U, L after expanding a double.
    a = np.array([[1, 1, 1], [1, 0, -3], [2, -3, -3]])
    assert round(np.linalg.det(a)) == -15
    # Arbitrary superpositions on the actual path. Different placements give
    # identical added phases. The U and L counts stay one each.
    s = t.Sector(((16, 12), (0, 16)), {0: 0, 12: 5, 16: 4}, (3, 3))
    assert len(s.words) == 6
    p = t.original([F(1088, 3507), F(608, 3507)])
    assert p["upper_at_12"] == pytest.approx([0, 0.5, 1], abs=1e-12)
    assert all(sum(F(p["prices"][v]) for v in word) == 0 for word in s.words)
    assert all(F(v) < 0 for v in p["with_prices"])


@pytest.mark.parametrize("x,y", [(0, 0), (1 / 6, -1 / 6), (0.03, 0.41)])
def test_three_symmetric_arms(x, y):
    # Eliminate the antisymmetric arms analytically. A sharp neutral pair
    # has half its weight in a dark arm with X=+1.
    c = np.array([[0, 2**-0.5, 2**-0.5], [2**-0.5, 0.5, -0.5], [2**-0.5, -0.5, 0.5]])
    h = np.diag([0, x, 0.5 + y]) + 1.5 * np.pi * (np.eye(3) - c)
    e, v = np.linalg.eigh(h)
    a = (v * np.exp(-1j * e / 3)) @ v.T
    insist = t.comparator(x, y)
    for j in (0, 1):
        scale = 1 if j == 0 else 0.5
        for key, k in (("neutral", 1), ("charged", 2)):
            expected = scale * abs(a[k, j]) ** 2 + (1 - scale) * (k == 1)
            assert insist[key][j] == pytest.approx(expected, abs=1e-12)
        effect = (a[:, j].conj() @ c @ a[:, j]).real
        assert insist["final_sign"][j] == pytest.approx(
            scale * effect + 1 - scale, abs=1e-12
        )
    fit = t.decode(insist)
    assert fit["neutral_sum"] == pytest.approx(x, abs=1e-12)
    assert fit["charged_sum"] == pytest.approx(y, abs=1e-12)


def test_calibration_and_receipt():
    actual = t.run()
    stored = json.loads((t.HERE / "result.json").read_bytes())

    def compare(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for key in a:
                compare(a[key], b[key])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                compare(x, y)
        elif isinstance(a, float):
            assert a == pytest.approx(b, abs=2e-11, rel=0)
        else:
            assert a == b

    compare(actual, stored)
    d = actual["changed_grammar"]
    assert d["disabled_fit"] is None
    assert d["conditional_margin"] > 0.00097
    assert d["offset_fit"]["neutral_sum"] > 0.16
    readings = d["readings"]
    for signs in product((-1, 1), repeat=8):
        tilted = {
            k: np.asarray(v) + t.TOL * np.array(signs[2 * j : 2 * j + 2])
            for j, (k, v) in enumerate(readings.items())
        }
        assert abs(t.decode(tilted)["neutral_sum"]) <= d["fit"]["neutral_error"]


def test_weak_contraction_and_central_charge():
    identity = np.eye(2).ravel()
    y = 0.5 * booked_generators().sum(axis=0)
    assert np.allclose(y, np.diag(t.Y[1:6]), rtol=0, atol=1e-12)
    for port in range(12):
        w = pulse(port, np.pi / 6)[3:, 3:]
        assert np.allclose(
            np.kron(w, w.conj()) @ identity, identity, rtol=0, atol=1e-12
        )


def test_insufficient_records_and_opposite_offsets():
    assert t.decode(t.comparator(), 0.2) is None
    # Let the dual upper have a negative additive price. Each total price
    # on the five reports then equals its value without corrections.
    q = np.array([0, 0, 0, -3, 3])
    y = np.array([0, -3, 3, -3, 3])
    shift = (2 * q - y) / 18
    assert shift[1] == 1 / 6 and shift[2] < 0
    assert np.array_equal(shift + shift[[0, 2, 1, 4, 3]], np.zeros(5))
