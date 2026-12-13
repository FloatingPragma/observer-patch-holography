"""Reconstruct the controlled comparison independently on the physical subsets."""
from itertools import combinations
from math import pi

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import vacancy_ladder as a


def cell(gateway, k, lower, excited):
    words = np.array([sum(1 << x for x in sites) for sites in combinations(range(12), k)])
    words.sort()
    has = ((words >> gateway) & 1).astype(bool)
    initial = (has == lower).astype(float)
    initial /= np.linalg.norm(initial)
    # Derive the even projector by walking from the measured port.
    opposite = set(range(12))
    reached = {gateway}
    for _ in range(2):
        reached = reached.union(*(set(e) for e in a.source.CELL_SEAMS if set(e) & reached))
    other, = opposite-reached
    even = (initial+(((words >> other) & 1) == lower)/np.sqrt((has == lower).sum()))/2
    symmetric = np.full(words.size, initial.mean())
    selected = even-symmetric if excited else symmetric
    p = selected@selected
    state = selected/np.sqrt(p)
    # Evolve under every local signed odd exchange. This calculation
    # works on all words rather than reducing to a single marked port.
    energy = np.zeros_like(state)
    for x, y in a.source.CELL_SEAMS:
        delta = ((words >> x) ^ (words >> y)) & 1
        images = words ^ (delta*((1 << x)+(1 << y)))
        energy += (state-state[np.searchsorted(words, images)])/2
    np.testing.assert_allclose(energy, (3 if excited else 0)*state, atol=1e-13)
    return p, state[~has], state[has]


def test_projection_and_signed_swap():
    for gate in a.source.GATES:
        key, ports = gate[:2]
        send, receive, target = a.source.RECEIVERS[key]
        for x in (ports[send], target[receive]):
            for k in range(1, 13):
                for positive in (True, False):
                    for mode in ([False, True] if k < 12 else [False]):
                        p, vacant, occupied = cell(x, k if positive else 12-k, positive, mode)
                        test = occupied if positive else vacant
                        np.testing.assert_allclose([p, test@test], a.projection(k, mode), atol=1e-13)
    for n, m, modes in [(0, 0, (0, 0)), (0, 0, (0, 1)), (5, 6, (1, 1)), (11, 0, (0, 0))]:
        a0, x0, x1 = cell(8, n+1, 1, False)
        b0, y0, y1 = cell(10, m, 0, False)
        a1, u0, u1 = cell(8, n, 0, modes[0])
        b1, v0, v1 = cell(10, m+1, 1, modes[1])
        p, q = a0*b0, a1*b1
        diag0 = (x0@x0)*(y0@y0)+(x1@x1)*(y1@y1)
        diag1 = (u0@u0)*(v0@v0)+(u1@u1)*(v1@v1)
        actual = [(p+q)/2, (p*diag0+q*diag1)/(p+q),
                  2*np.sqrt(p*q)*(x1@u0)*(y0@v1)/(p+q)]
        np.testing.assert_allclose(a.bridge(n, m, modes), actual, atol=1e-13)


def test_ladder():
    data = a.run(counts=True)
    assert len(data) == 5
    for report in data.values():
        assert report["field"] == .25 and len(report["bank"]) == 144
        for row in report["bank"]:
            lo, hi = row["energy"]
            assert -.055 < lo < 0 < hi < .056
            assert min(row["losses"]) > 0
        assert report["closure"][0] > -.123 and report["closure"][1] < .123
        with pytest.raises(ValueError, match="Unresolved"):
            a.read(report["copied"])
        for name, row in report["tests"].items():
            lo, hi = row["energy"]
            expected = dict(vacant=0, balanced=0, receiver=3, slower=1.5, donor=3,
                            two=6, shorter=6, driven=pi/2)[name]
            assert lo < expected < hi
            limit = dict(vacant=.0087, balanced=.0027, receiver=.0054, slower=.0054,
                         donor=.005, two=.0121, shorter=.0201, driven=.0087)[name]
            assert max(expected-lo, hi-expected) < limit


def test_reject_bad_selections_and_aliases():
    with pytest.raises(ValueError):
        a.projection(12, True)
    with pytest.raises(ValueError):
        a.bridge(-1, 5)
    with pytest.raises(ValueError):
        a.read([1, 2, 3])
    with pytest.raises(ValueError):
        a.difference([0, 1, a.SHOTS, 1], [a.SHOTS, 1, 0, 1], .25, 1)
