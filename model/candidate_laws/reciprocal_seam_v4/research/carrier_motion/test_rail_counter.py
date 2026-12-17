"""Independent counts, discarded measurement and period controls."""

import json
from fractions import Fraction as F

import numpy as np

from . import rail_counter as c


def test_all_four_receivers():
    q = json.loads(json.dumps(c.make()))
    assert q == c.read("rail_counter")
    assert q["gap"] == "1/64"
    assert max(F(d["max_error"]) for d in q["rows"]) < F(1, 1000)
    assert [v.denominator for v in c.code(2048)] == [1 << n for n in range(2049)]


def test_interrupted_control_and_two_site_period():
    s = c.Sector([(0, 1), (1, 2)], {0: 4, 1: 0, 2: 0}, [0, 0])
    v = s.evolve(1)
    center = np.array([w[1] == 4 for w in s.words])
    # two further updates after dephasing at one
    U = []
    for k in (1, 0):
        U.append(np.eye(3) + (1 + 1j) / 2 * (np.eye(3)[s.swaps[k]] - np.eye(3)))
    u = U[1] @ U[0]
    hit = lambda x: float(np.linalg.norm((u @ x)[center]) ** 2)
    assert abs(hit(v) - 5 / 8) < 1e-12
    assert abs(hit(v * center) + hit(v * ~center) - 3 / 8) < 1e-12
    p = c.Sector([(0, 1)], {0: 4, 1: 0}, [0])
    assert all(
        abs(p.distribution(n)[(4, 0)] - F(t)) < 1e-12
        for n, t in enumerate(c.read("rail_counter")["two_site_control"])
    )
