"""Independent integer cut readings and the two-line endpoint comparison."""

import json
from itertools import combinations

import numpy as np

from . import escape_work as e


def direct(x, q):
    line = np.zeros(456, int)
    line[x] = q
    s = np.cumsum(line)[:-1]
    assert s.sum() == 455 * q.sum() - x @ q
    h = int(np.sum((s - q.sum()) ** 2))
    return int(s.sum()), h


def test_price_floor_per_order_and_two_gap_choices():
    for side, floor in (("N", 12), ("P", 6)):
        b = int(side == "P")
        orders = {tuple(z) for z in e.orders(side)}
        assert len(orders) == 252
        for charges in orders:
            q = np.array(charges)
            assert sorted(q.tolist()) == [-3] * (2 - b) + [0] * (1 + b) + [1] * 6
            s = np.cumsum(q)[:-1]
            assert s @ (s - b) >= floor
            for i, j in combinations(range(1, 9), 2):
                if all(u.sum() % 3 for u in np.split(q, (i, j))):
                    a, c = s[i - 1], s[j - 1]
                    assert a * (a - b) + c * (c - b) >= 2
        assert e.lower(side) == floor


def test_every_gap_has_disjoint_witnesses():
    for side in ("N", "P"):
        for d in range(214):
            layouts = set()
            for j in (0, 1):
                for high in (False, True):
                    x, q = e.word(side, d, j, high)
                    assert 0 <= x.min() and x.max() <= 455
                    assert (np.diff(x) > 0).all()
                    assert {45, 46}.isdisjoint(x)
                    assert all(sum(z == 1) == 2 for z in q.reshape(3, 3))
                    layouts.add((tuple(x), tuple(q)))
                    s, h = direct(x, q)
                    assert (s, h, d) == e.read(x, q)
                    if side == "N":
                        assert s == (-4, 4)[high] and h == 12 + 2 * d
                    else:
                        assert s == 6 + 20 * high + j and h == 4101 + 2 * d - 5 * s
            assert len(layouts) == 4


def test_tomographic_receipt_and_thresholds():
    actual = e.receipt()
    stored = json.loads(e.OUT.read_bytes())
    assert stored["G"] == actual["G"] == [1557806859, 1557806858]
    for side, first in (("N", 45), ("P", 62)):
        assert stored[side].keys() == actual[side].keys()
        for key in stored[side]:
            if key.startswith("least_") or key.endswith(("gap", "floor")):
                np.testing.assert_array_equal(stored[side][key], actual[side][key])
                continue
            np.testing.assert_allclose(
                stored[side][key], actual[side][key], atol=10, rtol=0
            )

        def form(key):
            x, y, u, v = np.array(stored[side][key]) / e.SCALE
            z = u - 1j * v - (1 - 1j) * (x + y) / 2
            return np.array([[x, z], [z.conjugate(), y]])

        a = form("incoming_A_minus_prefix")
        s = form("incoming_S")
        previous = json.loads(e.OUT.with_name("release_gap.json").read_bytes())
        np.testing.assert_allclose(
            previous["records"][side][1]["electric"],
            stored[side]["free_G_minus_444_prefix"],
            rtol=0,
            atol=10,
        )
        ref = form("free_G_minus_444_prefix")
        m7 = form("free_S")
        bound = (332 if side == "N" else 425) * np.eye(2)
        if side == "P":
            bound = bound - 5 * m7
        np.testing.assert_allclose(
            bound / 108 - ref, form("extra_over_free_160"), atol=1e-10, rtol=0
        )
        assert np.linalg.eigvalsh(form("extra_over_free_160")).min() > (
            2.844 if side == "N" else 2.432
        )
        control = stored[side]["translated_G_words_S_rungs_gap"]
        delta = np.array(control) - np.array(stored[side]["G_words_S_rungs_gap"])
        np.testing.assert_array_equal(
            delta, np.tile([270, -810, 0] if side == "P" else [0, 0, 0], (4, 1))
        )
        for j in range(4):
            x, q = e.word(side, 160, j // 2, bool(j % 2))
            assert {45, 46}.isdisjoint(x - 90)
            assert tuple(control[j][:2]) == direct(x - 90, q)
        eye = np.eye(2)
        for d in (0, first - 1, first, 160, 213):
            records, v = e.endpoint(side, d, s)
            np.testing.assert_allclose(v.conj().T @ v, eye, atol=1e-12)
            np.testing.assert_allclose(
                v.conj().T @ (records[:, 0, None] * v), s, atol=1e-12
            )
            price = v.conj().T @ (records[:, 1, None] * v)
            if side == "P":
                price -= (446 * 9) * eye
            w = price / 108 - a
            np.testing.assert_allclose(
                w, form("paid_at_160") + (d - 160) * eye / 54, atol=1e-10, rtol=0
            )
            assert (np.linalg.eigvalsh(w).min() > 1e-6) == (d >= first)
    x, q = e.word("P", 160, 0, False, True)
    assert direct(x, q) == (486, 1991)
    assert e.read(x, q) == (486, 1991, 160)
    assert (1991 - 446 * 9) / 108 - 0.806 < -19.5
