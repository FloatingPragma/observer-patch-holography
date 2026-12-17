"""Unpacking, adverse histories and an independent reconstruction of the release."""

import json
from itertools import pairwise, product

import numpy as np
import pytest

from . import rail_history as r
from .test_motion import same, saved
from .test_rail_motion import alternate


def test_receipt():
    same(json.loads(json.dumps(r.make())), saved("rail_history"))


def test_exact_integer_moments():
    for x in ([42] * 4, [-101, 98, 98, 99], [10**9 + i for i in range(4)]):
        assert r.unpack([sum(t**j for t in x) for j in range(1, 5)]) == x
    with pytest.raises(ValueError):
        r.unpack([1, 0, 0, 0])


def test_first_eight_leave_an_exact_ambiguity():
    x = np.zeros((4, 4))
    x[:, 0] = np.arange(4)
    y = x.copy()
    y[2:, 0] = 2.5
    y[2:, 3] = np.array([-1, 1]) / (2 * r.C)
    for h in "PQ":
        m = r.rays(h)
        np.testing.assert_allclose(np.linalg.norm(m[:, 1:], axis=1), 1)
        a, b = (np.sort(t @ m.T, axis=0) for t in [x, y])
        np.testing.assert_allclose(a[:, :8], b[:, :8], atol=1e-13)
        assert abs(a[:, 8:10] - b[:, 8:10]).max() > 0.5


def test_sealed_release_and_unseen_channel():
    U = alternate()
    raw = saved("rail_screen")
    d = saved("rail_history")
    paths = {
        "G" + r.SITES[i] + r.SITES[j] + r.SITES[k]
        for i, j, k in product(range(11), repeat=3)
        if abs(U[i, 0] * U[j, i] * U[k, j]) > 1e-9
    }
    assert len(paths) == 72
    for panel in d["panels"].values():
        assert set(panel["route_check"]) == paths
        assert panel["closest_alternative"] > 26
        assert panel["preliminary"]["1"] == 18
    assert d["audit"]["nonzero_steps"] == sum(
        x != y for p in paths for x, y in pairwise(p)
    )
    # Exchange the complete held projection with a far different record.
    packets = raw["panels"]["P"]
    i, j = [d["panels"]["P"]["route_check"].index(s) for s in ("GGGG", "GBAJ")]
    packets[i][6:] = packets[j][6:]
    tol, partial = r.inverse(raw)
    with pytest.raises(ValueError, match="Reserved channels"):
        r.resolve(raw, partial, tol)
