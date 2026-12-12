"""Cross-check the local field cone and the response of both charged readers."""

from fractions import Fraction as F
from math import exp, log, sqrt

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import face_recoil as r


def offsets(*local):
    return tuple(1597173000+k for k in local)


FACES = (offsets(462, 463, 460, 416, 419, 417),
         offsets(463, 462, 468, 471, 469, 461),
         offsets(417, 422, 410, 457, 468, 462),
         offsets(422, 417, 419, 418, 421, 423))
EXTRA = offsets(419, 416, 428, 431, 429, 418)


def test_matching_two_step_means_and_boundary_failure_at_three():
    summary = r.predictions(FACES)
    for key, row in summary["means"].items():
        a, b = map(int, key)
        assert row["contrast9"] == [-21*a, -21*b, 3*(b-a)]
        assert row["contrast81"] == [-123*a-3*b, -123*b-3*a, 60*(b-a)]
        assert row["ordinary_current"] == 0
        assert row["exchange_current"] == 3*(a-b)
    assert r.boundary_control(FACES) == (0, F(-1, 27), F(-31, 243))
    assert r.boundary_control(FACES+(EXTRA,)) == (0, F(-1, 27), F(-32, 243))
    with pytest.raises(ValueError, match="complete"):
        r.geometry(FACES[:-1])


def test_quiet_operation_with_nonzero_incoming_readings():
    for a in (4, 5):
        for b in (4, 5):
            for flux in (F(1, 3), F(20, 27), F(-1, 27), 0):
                term, = r.repair_terms(a, b, flux)
                assert (term.left, term.right, term.flux, term.amplitude) == (a, b, flux, 1)
                assert r.swap_term(a, b, flux).flux == flux+3*(a-b)


def test_step_reversal_orientation_and_unchanged_common_field():
    faces = tuple(f[::-1] for f in FACES)[::-1]
    result = r.predictions(faces)
    assert result["means"] == r.predictions(FACES)["means"]
    edges, _ = r.geometry(faces)
    initial = {edge: F(k-7, 5) for k, edge in enumerate(edges)}
    idle = r.ElectricField(edges, initial, faces=faces)
    initial[r.B] -= 3
    live = r.ElectricField(edges, initial, faces=faces)
    for k in (0, 1):
        for field in idle, live:
            field.step()
        assert live.read(*r.A)-idle.read(*r.A) == -F(k, 27)
    for field in idle, live:
        field.step(inverse=True)
        field.step(inverse=True)
    assert [live.read(*e)-idle.read(*e) for e in r.READERS] == [0, -3, 0]


def test_forecast_uses_both_arms_of_each_contrast():
    b = r.bounds()
    n = b["per_branch"]
    assert b["trials_per_setting"] == 8*n
    assert b["radius"] < 1/54
    assert log(24)-n/4 < log(.001)
    assert 36*exp(-n*b["radius"]**2/(4*18*sqrt(3))) < .009001
    # Ground covariance of (E, area-scaled B) for the symplectic kick and drift.
    for lam in (1e-4, 1, 4, 6, 9):
        x = sqrt(lam)/3
        step = np.array([[1-x*x, x], [-x, 1.]])
        cov = 9*sqrt(lam/(1-x*x/4))*np.array([[1, x/2], [x/2, 1]])
        np.testing.assert_allclose(step@cov@step.T, cov, atol=1e-13)
        assert np.isclose(np.linalg.det(cov), 81*lam)
        assert cov[0, 0] <= 18*sqrt(3)+1e-13
