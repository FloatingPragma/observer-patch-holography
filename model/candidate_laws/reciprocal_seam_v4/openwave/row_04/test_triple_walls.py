"""Check the three-line reflection identities, native contacts and delivered reports."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import triple_walls as t


def test_exchange_and_individual_reflections():
    h, k = sp.symbols("h k")
    f, s = t.factor, t.w.incoming
    a, b = t.reflect(h), t.reflect(k)
    assert sp.cancel(f(k, h) / f(h, k) - s(h, k)) == 0
    assert sp.cancel(f(a, k) - f(h, k)) == 0

    def pass_pair(h, k):
        return s(k, h) * s(t.reflect(h), k)

    assert sp.cancel(f(k, a) / f(k, h) - pass_pair(h, k)) == 0
    assert sp.cancel(pass_pair(h, b) - pass_pair(h, k)) == 0
    assert sp.cancel(pass_pair(a, k) * pass_pair(h, k) - 1) == 0


def test_each_native_gate_including_double_occupancy():
    x, y, z = t.X, t.Y, t.Z
    a = np.arange(len(x))
    v = np.column_stack([a + 1j * a[::-1]] * 2)
    p = list(t.exchanges())
    for k in range(t.N - 1):
        flip = np.arange(t.N)
        flip[k : k + 2] = [k + 1, k]
        b, c, d = np.sort(flip[[x, y, z]], axis=0)
        dest = b + c * (c - 1) // 2 + d * (d - 1) * (d - 2) // 6
        occupied = (np.abs(np.array([x, y, z]) - k - 0.5) == 0.5).sum(0) == 2
        assert occupied.sum() == t.N - 2
        expected = (v + 1j * v[dest]) / (1 + 1j)
        expected[occupied, 1] *= -1j
        trial = v.copy()
        t.turn(p, trial, [k], control=True)
        np.testing.assert_array_equal(trial, expected)


def test_release():
    old = json.loads(Path(t.__file__).with_suffix(".json").read_text())
    check(t.read(), old)
    assert len(old["layers"]) == 4 and old["transform_size"] == 64
    assert len(old["prices"]) == 10 and len(old["holders"]) == 48
    assert 0 < old["residue"] < 0.01548
    for stop in old["bounds"]:
        for key, bound in zip(
            ("4", "6", "8", "10"), (0.9338, 0.99284, 0.99891, 0.9996), strict=True
        ):
            assert stop[key]["close"] > bound
    a, b = old["reports"][0], old["reports"][3]
    assert a["beyond_start_and_close"] == [0, 0]
    assert b["count"] == 800
    assert (
        b["beyond_start_and_close"][0] > 0.9407
        and b["beyond_start_and_close"][1] < 0.029
    )
    assert b["past_25_and_close"][0] > 0.7678 and b["past_25_and_close"][1] < 0.018
    assert old["balance"]["held_lowers"] == 68
    for bit, row in enumerate(old["signs"]["x_words"]):
        for label, rate in [("encoded", 1), ("copied_colour", 0.5)]:
            joint = np.array(row[label]).reshape(2, 2, 2)
            for axis in range(3):
                np.testing.assert_allclose(joint.sum(axis), 0.25, atol=1e-13, rtol=0)
            assert (
                sum(q for i, q in enumerate(joint.ravel()) if i.bit_count() % 2 == bit)
                == rate
            )
