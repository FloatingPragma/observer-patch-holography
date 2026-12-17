"""Independent causal, sensitivity and clock checks of the recovered tree."""

import json
from itertools import permutations
from math import atanh, hypot, pi

import numpy as np
import pytest

from . import journal_motion as jm
from . import visit_score
from .test_motion import same, saved
from .test_patch_transfer import analytic


def test_journal_kinematics():
    data = jm.make()
    same(json.loads(json.dumps(data)), saved("journal_motion"))
    scores = visit_score.make()
    same(scores, saved("visit_score"))
    assert scores["count"] == 216 and scores["max_error"] < 1.8e-7
    assert scores["min_current"] > 0.005
    assert scores["max_position_difference"] < 1.1e-7
    assert scores["max_velocity_difference"] < 3.1e-10
    assert 0.06215 < scores["launch_A_concurrent_shift"] < 0.06216
    assert len(data["precedes"]) == 10
    assert data["causal_past"] == [["PK"], ["PK", "PV"], ["PK", "PV", "PW"]]
    w = hypot(pi / 4, 1 / 216)
    tau = w / atanh(1 / 216 / w)
    for lo, t, hi in data["intervals"]:
        assert lo < tau < hi and lo < t < hi and hi - lo < 0.12


def test_all_orders_of_four_contacts():
    # No phases, energies or degree information enter the inference.
    rng = np.random.default_rng(759)
    for order in permutations(["PK", "PV", "PW", "VX"]):
        word = (*order, "WZ", "XT", "VH", "WY")
        f = np.eye(9, dtype=complex)
        for edge in word:
            i, j = map(jm.M.index, edge)
            u = np.array([[1, 1j], [1j, 1]]) / np.sqrt(2)
            f[[i, j]] = u @ f[[i, j]]
            f = np.exp(1j * rng.normal(size=(9, 1))) * f
        g, dep = jm.order(f)
        assert set(word) == set(dep.nodes)
        assert all(word.index(i) < word.index(j) for i, j in dep.edges)
        assert len(g.edges()) == 8
    with pytest.raises(ValueError, match="spanning tree"):
        jm.order(np.eye(9))


def test_cuts_without_clock_synchronization():
    gates = analytic()
    g, _ = jm.order(gates[-1])
    data = saved("journal_motion")
    rng = np.random.default_rng(1549413)
    z = rng.normal(size=(9, 8)) + 1j * rng.normal(size=(9, 8))
    z /= np.linalg.norm(z)
    p = [(abs(u @ z) ** 2).sum(axis=1) for u in gates]
    flows = jm.contributions(g, [p[0], p[5]])
    matched = jm.history(
        p[0], flows, [[v for s in data["earliest"][:j] for v in s] for j in range(1, 6)]
    )
    assert np.max(abs(matched - np.asarray(p))) < 1e-13
    smallest = jm.history(p[0], flows, data["causal_past"])
    # V,X keep their pre-visit values on the past of PW.
    ids = list(map(jm.M.index, "VX"))
    at_p = p[3].copy()
    at_p[ids] = p[2][ids]
    assert abs(at_p - smallest[3]).max() < 1e-13
    assert abs(at_p - p[3]).max() > 0.001
