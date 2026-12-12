"""Cross-check the inverse instrument with a cut solve and an untruncated oscillator."""

import cmath
import json
from math import acos, sin

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.light_balance.support.fringe import (
    measure as f,
)

RECEIPT = json.loads(f.OUT.read_text())
CASES = RECEIPT["cases"]


def test_replay_and_blind_controls():
    assert f.run() == RECEIPT
    h = CASES["H"]
    assert np.allclose(
        h["rates"], CASES["common_load_extra"]["rates"], atol=1e-13, rtol=0
    )
    assert abs(CASES["local_extra"]["stationary"] - h["stationary"] - 0.05) < 1e-9
    assert CASES["added_loop"]["stationary"] is None
    assert CASES["added_loop"]["largest_complex_error"] > 8e-5
    for unreadable in (0.5, 1):
        with pytest.raises(ValueError):
            f.decode([[unreadable, 0.5]] * 3)
    broken = [row.copy() for row in h["rates"]]
    broken[2][1] -= 0.001
    assert f.decode(broken)["stationary"] is None


def test_rates_and_stationary_work_from_independent_cut_solve():
    source = json.loads(f.b.support.OUT.read_text())["source"]
    sites = sorted(set(sum(source["faces"], [])))
    # Use the divergence equations alone, without the supplied gradients or face inverse.
    edges = sorted(
        {tuple(sorted(e)) for face in source["faces"] for e in f.b.support.walk(face)}
    )
    cut = np.array([[int(i == a) - int(i == b) for a, b in edges] for i in sites])
    q = np.array([source["load_and_thirds"][str(i)][1] for i in sites])
    for name, answer in (("H", -1 / 12), ("B", 1 / 28), ("other_lower_moved", 5 / 84)):
        row = CASES[name]
        start = q.copy()
        if name == "other_lower_moved":
            a, b = sites.index(f.OTHER), sites.index(f.b.STORE)
            start[a], start[b] = start[b], start[a]
        kicked = start.copy()
        kicked[sites.index(f.b.A)] += 3
        kicked[sites.index(row["receiver"])] -= 3

        def price(rho):
            e = np.linalg.lstsq(cut, rho, rcond=None)[0]
            assert np.max(abs(cut @ e - rho)) < 1e-12
            return e @ e / 36

        change = price(kicked) - price(start)
        assert abs(change - answer) < 1e-13
        assert abs(row["stationary"] - change) < 1e-9
        assert abs(row["radiation"] - 1 / 14) < 1e-9
        theta = acos(11 / 18)
        occupation = 1 / (14 * 3 * sin(theta))
        for n, (x, y) in enumerate(row["rates"], 1):
            overlap = cmath.exp(
                -1j * n * change / 3 + occupation * (cmath.exp(-1j * n * theta) - 1)
            )
            assert abs(complex(2 * x - 1, 2 * y - 1) - overlap) < 4e-14


def test_one_wait_has_two_readings_with_identical_counts():
    # Keep the first visibility and phase fixed, change the oscillator and stationary price.
    x, y = CASES["H"]["rates"][0]
    z = complex(2 * x - 1, 2 * y - 1)
    for eig in (4, 7):
        theta = acos(1 - eig / 18)
        population = -cmath.log(z).real * 18 / eig
        cost = -3 * (cmath.phase(z) + population * sin(theta))
        fit = cmath.exp(-1j * cost / 3 + population * (cmath.exp(-1j * theta) - 1))
        assert abs(z - fit) < 1e-14
        if eig == 4:
            assert abs(cost + 1 / 12) > 0.02
        else:
            assert abs(cost + 1 / 12) < 1e-12
