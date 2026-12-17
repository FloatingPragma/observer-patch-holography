"""Independent residual, common-energy and two-source consistency checks."""

import json
from math import isclose, log, pi

import numpy as np
import pytest
from scipy.optimize import linprog

from . import radial as r


def test_archive():
    data = json.loads(json.dumps(r.evaluate()))
    assert data == json.loads((r.HERE / "result.json").read_text())
    assert sum(data["counts"].values()) == 294
    assert data["counts"]["unidentified_zero"] == 41
    assert isclose(data["sharp_infimum_nonzero"], 11 * log(4 / 3) / 318)
    assert isclose(
        data["own_rank"]["distance_to_rank_two"], log(2) / (6 + 3 * log(1.5) / log(2))
    )
    assert isclose(data["outer_pair"]["common_energy_own_min"], log(2) / 14)


def test_direct_signed_minimum():
    # Minimize the common entry bound without the triple formula.
    for k in (0, 0.35, pi / float(2 * r.R[-1]) - 1e-6):
        pts = np.array([r.x(float(v), k) for v in r.R])
        M = np.column_stack((pts, 1 / pts))
        for s in (
            np.array([0.7, 0.7, 0, 0]),
            np.array([0.2, 0.9, -0.1, 0.8]),
            np.full(4, log(4 / 3)),
        ):
            lp = linprog(
                [0, 0, 1],
                A_ub=np.column_stack((np.vstack((M, -M)), -np.ones(8))),
                b_ub=np.r_[s, -s],
                bounds=[(None, None)] * 3,
                method="highs",
            )
            assert lp.success and abs(lp.fun - r.residual(s, pts)) < 1e-10


def test_ratios_and_moment_basis():
    for k in (0, 0.2, 0.7):
        pts = [r.x(float(t), k) for t in r.R]
        rows = [[u + 1 / u, 2 * u - 3 / u] for u in pts]
        ratios = r.recover_ratios(rows[:3])
        assert np.allclose(ratios, [pts[1] / pts[0], pts[2] / pts[1]])
        assert np.allclose(
            ratios, r.recover_ratios([[v - u, 3 * u + v] for u, v in rows[:3]])
        )
        assert r.residual([v for u, v in rows], pts) < 1e-12
    with pytest.raises(ValueError):
        r.recover_ratios([(1, 2)] * 3)


def test_three_signed_can_alias():
    # The common column for any two inequivalent moment planes on a triple.
    radii = np.asarray(r.R, dtype=float)
    a, b = [np.array([r.x(v, k) for v in radii]) for k in (0, 0.7)]
    M = np.column_stack((a, 1 / a, -b, -1 / b))
    c = np.linalg.svd(M[:3])[2][-1]
    assert np.linalg.norm(M[:3] @ c) < 1e-12
    assert abs(M[3] @ c) > 1e-5


def test_positive_inversion():
    with pytest.raises(ValueError):
        r.invert_positive([1, 2, 3], [0.5, 0.5, 0.5])
    for k in (0.0, 0.1, 0.4, 0.8):
        X = [r.x(v, k) for v in [0.75, 1.05, 1.6]]
        slopes = [0.7 * z - 0.2 / z for z in X]
        assert abs(r.invert_positive([0.75, 1.05, 1.6], slopes) - k) < 1e-11
