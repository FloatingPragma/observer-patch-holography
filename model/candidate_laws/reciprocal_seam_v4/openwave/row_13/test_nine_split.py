"""Check the tensor separation, full guide projections and switching witnesses."""

from itertools import permutations
from pathlib import Path
import json

import numpy as np
from scipy.linalg import expm

from . import nine_split as n

DATA = json.loads(Path(n.__file__).with_suffix(".json").read_bytes())


def half(start, size, lower, field):
    names = [1] * 3 + [5] * lower + [4] * (size - 3 - lower)
    rows = sorted(set(permutations(names)))
    w = np.asarray(rows)
    # The final cut is paid even when the load cannot cross it.
    cuts = field + np.asarray(n.s.p.e.m.Q)[w].cumsum(1)
    electric = (cuts**2).sum(1) / 108
    eye = np.eye(len(w))
    u = eye
    d = np.zeros_like(eye, dtype=complex)
    for layer in n.s.LAYERS:
        h = np.diag(electric)
        for link in layer:
            j = link - start
            if 0 <= j < size - 1:
                swapped = w.copy()
                swapped[:, [j, j + 1]] = w[:, [j + 1, j]]
                t = eye[[rows.index(tuple(x)) for x in swapped]]
                t[(w[:, j] == 1) & (w[:, j + 1] == 1)] *= -1
                h += n.s.G * (eye - t)
        d += u.conj().T @ h @ u
        u = expm(-1j * h) @ u
    _, v = np.linalg.eig(u)
    assert np.linalg.norm(v.conj().T @ v - eye) < 1e-10
    return min(np.diag(v.conj().T @ d @ v).real)


def test_floors():
    n.verify(n.read(), DATA)
    for name, number, expected in (("N", 2, 4.59582282), ("P", 1, 4.91433797)):
        floors = []
        for c, panel in enumerate(DATA[name], 3):
            assert panel["cut"] == c
            assert len(panel["sharp"]) == sum(row["lines"] for row in panel["sectors"])
            assert len(panel["sharp"]) == (60 if c in (3, 6) else 120)
            seen = set()
            for row in panel["sectors"]:
                q = row["left_charge"]
                seen.add(q)
                price = row["least"] * 32 / n.UNIT
                left = half(0, c, 1 - q, 0)
                right = half(c, 9 - c, number - 1 + q, 3 * q)
                assert abs(left + right - price) < 2e-8
                floors.append(price)
            assert seen == {
                1 - i for i in range(number + 1) if i <= c - 3 and number - i <= 6 - c
            }
        assert abs(min(floors) - expected) < 2e-8
        assert min(floors) - 2e-6 > (4.59582 if name == "N" else 4.91433)


def test_reversal():
    for name, x, y, margin in (
        ("N", "LCCCULCCCU", "CCCLUCCCLU", 0.074),
        ("P", "LCCCUCCUCL", "LCCCUUCCCL", 0.162),
    ):
        a, b = [r["sharp"] for r in DATA[name][1:3]]
        for z in x, y:
            assert z[4] == "U" and z[:4].count("C") == 3 and z[:4].count("L") == 1
        assert 32 * min(a[x] - a[y], b[y] - b[x]) / n.UNIT - 64e-5 > margin


def test_each_allocation():
    def contrast(ports):
        a, b = np.array(ports).reshape(2, 2, 2) / n.UNIT
        return 16 * np.linalg.norm(a[:, 0] - a[:, 1] - b[:, 0] + b[:, 1])

    for name in "NP":
        for panel in DATA[name]:
            for row in panel["sectors"]:
                y = row["control"]
                assert y in panel["sharp"]
                assert 1 - y[: panel["cut"]].count("L") == row["left_charge"]
                assert contrast(row["divided"]) < 1e-7
                assert contrast(row["joined"]) - 64 * np.sqrt(2) * 1e-5 > 0.068
