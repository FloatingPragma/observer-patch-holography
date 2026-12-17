"""Replay the terminal measurements and check the eight-seat words without exponentials."""

import json
from pathlib import Path

import numpy as np

from ..journey.test_readings import assert_same
from . import radii as r


def trace(word):
    # Physical DB, BA, AC, CX, XZ, CU, UT edges. Values have a common
    # omitted normalization 1/sqrt(2). All operations below are dyadic.
    edges = ((0, 1), (1, 2), (2, 3), (3, 4), (4, 5), (3, 6), (6, 7))
    v = np.eye(8, dtype=complex)
    price = np.zeros(3)
    labels = v[:, [0, 2, 4]] + v[:, [1, 3, 5]] * [-1, -1, 1]
    for k in word:
        i, j = edges[k]
        diff = v[i] - v[j]
        u = diff @ labels
        price += (u.real**2 + u.imag**2) / 2
        v[i] -= (1 + 1j) * diff / 2
        v[j] += (1 + 1j) * diff / 2
    return v, price, v @ labels


def test_exact_programs():
    for name in r.CODES:
        v, cost, result = trace(r.BALANCED[name])
        assert np.array_equal(v, trace(r.WORDS[name])[0])
        assert np.array_equal(cost, [17, 17, 5])
        assert np.array_equal(result[::2] * [-1, -1, 1], result[1::2])
        for signal in result[::2, :2].T:
            low, high = signal.reshape((2, 2))
            xy = 2 * np.vdot(low, high)
            z = 2 * np.vdot(low, low).real - 1
            assert (xy.real, xy.imag, z) == r.VECTORS[name]


def test_replay():
    data = r.run()
    assert_same(data, json.loads(Path(__file__).with_name("radii.json").read_text()))
    for name, row in data["programs"].items():
        for label, readings in row["labels"].items():
            assert sum(readings["price"]) == r.N
            if label == "blank":
                assert readings["action_in_k"] == 0
                continue
            assert all(sum(x) == r.N for x in readings["held_xyz"])
            lo, hi = readings["radius_interval"]
            assert lo <= np.linalg.norm(r.VECTORS[name]) <= hi
