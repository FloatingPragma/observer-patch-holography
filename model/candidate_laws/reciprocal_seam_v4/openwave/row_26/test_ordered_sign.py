"""Exact local identity, direct colour record, and independent singlet representation."""

import json
from math import log, sin, sqrt

import numpy as np

from ..row_13 import escape
from . import ordered_sign as m
from . import pair_balance


def test_all_three_colour_columns():
    # Every coefficient is dyadic, and the external three letters are spectators.
    eye = np.eye(27)
    words = np.arange(27).reshape((3,) * 3)
    s, t = [eye[words.swapaxes(i, i + 1).ravel()] for i in range(2)]
    for a, b in [(s, t), (t, s)]:
        p, q, r = [(eye - g) / 2 for g in (a, b, a @ b @ a)]
        first = eye - (1 + 1j) * p
        end = (eye + 1j * a @ b @ a) / (1 + 1j)
        ordered = p + 2 * first.conj().T @ q @ first
        np.testing.assert_array_equal(ordered, r + 2 * end.conj().T @ p @ end)


def test_phase_on_product_of_halves():
    # cos(t/2):sin(t/2) = 8:±1. Keep the common denominator out of
    # the contractions. All intermediate entries are small Gaussian integers.
    raw = np.zeros((3,) * 6, int)
    words = np.array(pair_balance.WORDS) - 1
    raw[tuple(words.T)] = np.array(pair_balance.initial((0, 1, 2)), int).ravel()
    a = raw.reshape(-1)
    arms = [8 * a + sign * 1j * m.swap(a, 2) for sign in (-1, 1)]
    norm = 36 * 65
    for x in arms:
        assert np.vdot(x, x) == norm
    minus, plus = (x.reshape(27, 27) for x in arms)
    np.testing.assert_array_equal(minus @ minus.conj().T, plus @ plus.conj().T)
    np.testing.assert_array_equal(minus.conj().T @ minus, plus.conj().T @ plus)

    for origin, direction in (("A", 1), ("B", -1)):
        for site in (2, 3):
            for sign, x in zip((-1, 1), arms, strict=True):
                # Keep all contacts live until each comparison, and multiply
                # by 2 per contact in the squared norm.
                direct = 0
                scale = 1
                for row in m.WEIGHTS[origin]:
                    weights = row if site == 2 else row[::-1]
                    edges = range(len(row) == 2, 5, 2)
                    for j, w in zip(edges, weights, strict=True):
                        hit = x[m.WORDS[j] == m.WORDS[j + 1]]
                        direct += w * (norm - 2 * np.vdot(hit, hit).real / scale)
                    for j in edges:
                        x = x + 1j * m.swap(x, j)
                        scale *= 2
                assert 195 * direct == norm * (325 + direction * sign * 32)


def test_det_product_and_direct_preparations():
    ref = m.source()
    assert abs(np.vdot(ref, ref) - 1) < 1e-14
    for i in range(6):
        for j in range(i + 1, 6):
            pair = np.moveaxis(ref.reshape((3,) * 6), (i, j), (0, 1)).reshape(9, -1)
            if (i + j) % 2:
                np.testing.assert_allclose(pair @ pair.T, np.eye(9) / 9, atol=1e-15)
            else:
                np.testing.assert_array_equal(
                    pair.reshape(3, 3, 81), -pair.reshape(3, 3, 81).swapaxes(0, 1)
                )
    x = dict(m.settings())
    for i in range(6):
        for j in range(i + 1, 6):

            def reduced(v):
                u = np.moveaxis(v.reshape((3,) * 6), (i, j), (0, 1)).reshape(9, -1)
                return u @ u.conj().T

            np.testing.assert_allclose(
                reduced(x["minus"]), reduced(x["plus"]), atol=1e-15
            )


def test_active_records():
    data = json.loads(m.OUT.read_bytes())
    assert data == m.report()
    assert data["chart"] == json.loads(m.guide.OUT.read_bytes())["chart"]
    for arm, bank in data["arms"].items():
        for origin, row in bank.items():
            for site in (2, 3):
                plain, p, r = np.asarray(row["signs"][site - 2]) / m.UNIT
                q = m.price(row, site, origin)
                assert abs(q - (2 * p + 1 - r)) < 1e-11
                if arm == "swapped":
                    assert abs(q - 5 / 3) < 1e-11 and abs(p - 2 / 3) < 1e-12
                    continue
                t = {"minus": -m.DIAL, "reference": 0, "plus": m.DIAL}[arm]
                sign = 1 if origin == "A" else -1
                assert abs(q - 5 / 3 - sign * sin(t) * (4 - site) / 3) < 1e-11
                assert abs(r - 2 * sin(t / 2) ** 2 / 3) < 1e-12
                if site == 2 and origin == "A":
                    assert abs(plain - 1 / 3) < 1e-12
                h = -p * log(p) - (1 - p) * log(1 - p)
                edge = p * log(3) + (1 - p) * log(6)
                deficit = p * log(3 * p) + (1 - p) * log(1.5 * (1 - p))
                assert abs(h + edge + deficit - log(9)) < 1e-14


def test_singlet_crosscheck_and_one_sided_obstruction():
    swaps, w = escape.projection()
    # Send 012,345 to alternating positions, retaining the determinant signs.
    for i in [2, 1, 3]:
        w = swaps[i] @ w
    eye = np.eye(5)
    for i in [0, 1, 2, 3]:
        outer = swaps[i] @ swaps[i + 1] @ swaps[i]
        assert np.linalg.norm(outer @ w + w) < 1e-12
    for active, other in [(1, 2), (2, 1)]:
        p = (eye - swaps[active]) / 2
        q = (eye - swaps[other]) / 2
        turn = eye - (1 + 1j) * p
        ordered = p + 2 * turn.conj().T @ q @ turn
        values, vec = np.linalg.eigh(ordered)
        assert abs(values[0] - (3 - sqrt(3)) / 2) < 1e-12
        # This singlet would have to receive negative probability.
        assert ((vec[:, 0].conj() @ ordered @ vec[:, 0]).real - 1) / 2 < -0.18
        for name, x in m.settings():
            if name == "swapped":
                u = swaps[1] @ w
            else:
                t = {"minus": -m.DIAL, "reference": 0, "plus": m.DIAL}[name]
                u = w + (np.exp(-1j * t) - 1) * (w - swaps[1] @ w) / 2
            _, r, even = m.sign_rates(x, 2, "A" if active == 1 else "B")
            assert abs(u.conj() @ ordered @ u - (1 - even + 2 * r)) < 1e-12
