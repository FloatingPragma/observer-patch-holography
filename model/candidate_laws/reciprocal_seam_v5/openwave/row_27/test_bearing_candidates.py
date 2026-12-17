"""Independent sector replay and endpoint checks for the off-line fork contacts."""

import json
from fractions import Fraction as F
from itertools import pairwise
from math import exp

import numpy as np
from scipy.linalg import expm

from ..echo import pilot
from . import bearing_candidates as b


def test_world_and_samples():
    data = json.loads(b.OUT.read_bytes())
    assert data == b.report()
    assert data["sin2_branch_770_781_then_views"] == [
        ["1/3", "1/393", "1/339", 14],
        ["5/9", "5/1854", "5/1449", 14],
    ]
    rows = data["replies"]
    n = data["attempts"]
    counts = [data["refused"], *(r["count"] for r in rows), data["late"]]
    assert sum(counts) == n
    for k, units in zip(counts, [16, 36, 9, 9, 90], strict=True):
        assert abs(F(k, n) - F(units, 160)) < F(6, 1000)
    assert 10 * exp(-2 * n * 0.006**2) < 1e-7


def test_complete_stopped_law():
    ranks, _ = b.panel()
    sector = b.sector(ranks)
    assert not np.any(sector.fluxes)
    homes = [sector.owners[w.index(4)] for w in sector.words]
    steps = [expm(-1j * sector._generator(layer)) for layer in sector.layers]
    psi = np.zeros(len(homes), complex)
    psi[homes.index(729)], psi[homes.index(731)] = 2, 1j
    start = abs(steps[1] @ (psi / np.sqrt(5))) ** 2
    assert abs(start[homes.index(729)] - 0.1) < 1e-14
    active = {(731,): start[homes.index(731)]}
    found = {}
    for k in range(1, 9):
        step = steps[(k + 1) % 4]
        remaining = {}
        for trace, p in active.items():
            if k % 4 == 0 and trace[-1] in (729, 731):
                found[trace] = p
                continue
            if k < 8:
                for home, q in zip(
                    homes, abs(step[:, homes.index(trace[-1])]) ** 2, strict=True
                ):
                    if q > 1e-25:
                        remaining[(*trace, home)] = p * q
        active = remaining
    exact = b.returns(sector.layers)
    assert (
        set(found)
        == set(exact)
        == {
            (731,) * 4,
            (731,) * 2 + (730,) * 4 + (731,) * 2,
            (731,) + (728,) * 4 + (731,) * 3,
        }
    )
    for path, p in found.items():
        assert abs(p - float(exact[path])) < 1e-14


def test_held_charged_endpoint_control():
    ranks, _ = b.panel()
    for end in (780, 781):
        path = [550, 729, 731, 730, 777, 782, 783, end]
        indices = sorted(
            pairwise(range(8)),
            key=lambda ij: ranks[tuple(sorted(path[i] for i in ij))],
        )
        assert indices == [(0, 1), (1, 2), (6, 7), (5, 6), (3, 4), (4, 5), (2, 3)]
        for sender in (0, 7):
            trial = pilot.study(
                [b.BASE + i for i in path], sender, 5, ordered_edges=indices
            )
            target = b.BASE + path[7 - sender]
            far = next(r for r in trial["results"] if r["mirror"] == target)
            assert far["mark"] == 10 and far["visits"] == 7
            assert far["joint_first"] == far["response_first"] == 22
            assert 0.00205 < far["contrast_at_joint"] < 0.00206
            assert 0.000059 < far["joint_probability"] < 0.000060
