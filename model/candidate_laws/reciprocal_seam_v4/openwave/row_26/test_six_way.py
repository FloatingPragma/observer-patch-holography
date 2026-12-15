"""Prepared joint parity arms, invisible marginals and distinguishable end scores."""

from itertools import product, combinations
from fractions import Fraction
import json
import numpy as np
from sympy import Matrix, zeros
from . import six_way as s, steady_window as w, six_readings as read


def test_positive_preparation():
    eye = np.eye(9, dtype=int)
    x = 3 * eye.reshape(3, 3, 3, 3).swapaxes(0, 1).reshape(9, 9) - eye
    assert not np.any(x.reshape(3, 3, 3, 3).trace(axis1=1, axis2=3))
    assert not np.any(x.reshape(3, 3, 3, 3).trace(axis1=0, axis2=2))
    for sign in (-1, 0, 1):
        p = Fraction(0)
        for v in product([1, -1], repeat=3):
            ranks = [6 if i > 0 else 3 for i in v]
            y = int(np.prod([3 * i - 1 for i in v]))
            weight = Fraction(int(np.prod(ranks)), 729) * (1 + Fraction(sign * y, 64))
            assert weight >= 0
            p += weight
        assert p == 1
    assert 64 * Fraction(1, 2048) < Fraction(34, 1000)


def test_fifteen_and_blind_span():
    a = s.steady()
    assert json.loads(s.OUT.read_bytes()) == s.report()
    assert json.loads(w.OUT.read_bytes()) == w.report()
    assert a.rank() == 2
    assert a[3, :] == a[0, :] + a[1, :] + a[2, :]
    assert 5 * a[0, :] + 2 * a[1, :] + a[2, :] == zeros(1, 15)
    v = Matrix.hstack(*(s.contrast(k) for k in combinations(range(6), 3)))
    assert v.rank() == 5 and (a * v).rank() == 2
    assert not np.any(read.PRODUCTS @ np.array(v, dtype=int))
    for i, y in {
        "051423": -0.16925496398199,
        "041523": 0.16509463724635,
        "012345": 0.00761039375274,
    }.items():
        assert abs(float(a[3, s.NAMES.index(i)]) - y) < 1e-13


def test_isolated_signals_on_fresh_copies():
    a = s.steady()
    expected = {
        "fixed_pressure": [0, 0.021123409599889224],
        "fixed_score": [0.004953557530808835, 0],
        "null": [0, 0],
    }
    for key, v in s.controls().items():
        assert sum(map(abs, v)) == 1
        z = a * v
        assert (z[0] == 0) == (key != "fixed_score")
        assert (z[3] == 0) == (key != "fixed_pressure")
        np.testing.assert_allclose(
            [float(z[0]), float(z[3])], expected[key], atol=1e-14
        )
        assert s.gram(2) * v == zeros(15, 1)
        # Pass the detector only the joint labels. A uniform reserve suffices
        # for this test since any unchanged background subtracts out.
        prods = read.PRODUCTS
        for n in (4, 5):
            ans = []
            for blue in read.settings(n):
                ids = list(read.active(blue))
                ans.append(
                    prods[:, ids] @ np.asarray(v, dtype=float).ravel()[ids] / 2048
                )
            plus = (1 + np.array(ans)) / 729
            minus = (1 - np.array(ans)) / 729
            assert np.min(plus) > 0 and np.min(minus) > 0
            np.testing.assert_array_equal(plus.sum(1).round(12), np.ones(n))
            decoded = 1024 * read.estimate(plus, minus)
            np.testing.assert_allclose(decoded, np.array(v, float).ravel(), atol=1e-13)
            np.testing.assert_allclose(
                np.array(a, float) @ decoded, np.array(z, float).ravel(), atol=1e-13
            )


def test_equal_histograms_outside_the_family():
    # Use the one-marker space in the order of the changed letter. The
    # perturbation spends only the uniform reserve of the ordered reference.
    words = np.eye(6, dtype=int)
    f, price = w.s.active(words)
    change = -np.eye(6)[::-1] / 6
    assert Fraction(729, 6 * 4096) < Fraction(34, 1000)
    assert not np.any(np.diag(change))
    np.testing.assert_allclose(f @ change @ f.conj().T, change, rtol=0, atol=1e-14)
    np.testing.assert_allclose(
        np.einsum("kij,ji->k", price, change),
        np.array([0, 0, 1, 0, 0, 1, 1]) / 6,
        atol=1e-14,
        rtol=0,
    )
