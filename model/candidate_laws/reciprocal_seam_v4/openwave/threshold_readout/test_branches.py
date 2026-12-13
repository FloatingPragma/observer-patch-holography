"""A held third count decides a concrete clock ambiguity. Check all interval exclusions."""

import json
from math import hypot, pi

import numpy as np
from scipy.linalg import expm

from ...dynamics import Sector
from .branches import HERE, scan


def test_all_histories():
    table = scan()
    assert table == json.loads((HERE / "branches.json").read_bytes())
    assert len(table["panels"]) == 12
    for i in range(12):
        row = table["panels"][f"panel_{i:02d}"]
        if i % 2:
            assert row["overlaps"] == 1 and row["first"] == [[0, 0]]
        else:
            assert row["overlaps"] == 765


def read(tau, field):
    s = Sector(((0, 2), (0, 1)), {0: 5, 1: 4, 2: 0}, (field, -3))
    v = s.launch()
    row = []
    for j in (0, 1, 0):
        v = expm(-1j * tau * s._generator([j])) @ v
        p = np.sum(abs(v[np.array(s.words)[:, 2 - j] == 5]) ** 2)
        o = np.sum(abs(v - v[s.swaps[j]]) ** 2) / 4
        row.append([p, o])
    if tau == 1:
        np.testing.assert_allclose(v, s.evolve(3), rtol=0, atol=1e-13)
    return np.array(row)


def test_rival():
    tau = pi / hypot(pi / 4, 1 / 24) - 1
    src = json.loads((HERE / "origin.json").read_bytes())["panels"]
    for f in (0, -1):
        measured = read(1, f)
        rival = read(tau, f)
        baseline = src[f"panel_{-f:02d}"]["reports"]
        np.testing.assert_allclose(
            measured[:2], [[m["p"], m["odd"]] for m in baseline], atol=1e-13, rtol=0
        )
        if f == 0:
            np.testing.assert_allclose(measured[:2], rival[:2], rtol=0, atol=1e-13)
            np.testing.assert_allclose(
                [measured[2, 1], rival[2, 1]],
                [0.4623761682, 0.5851070104],
                atol=1e-10,
                rtol=0,
            )
        else:
            assert rival[0, 0] - measured[0, 0] > 0.0039
