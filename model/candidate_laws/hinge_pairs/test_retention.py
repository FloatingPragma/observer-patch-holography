"""Recovery after calibration, loss of a record and the boundary of observability."""

import json
from pathlib import Path
import numpy as np
import pytest
from . import retention as power, retention_trial

ROOT = Path(__file__).parent


@pytest.mark.parametrize("control", [False, True])
def test_receipts(control):
    rows = retention_trial.survey(control)
    folder = ROOT.parent / "hinge_corners" if control else ROOT
    if rows != json.loads((folder / "retention.json").read_text()):
        pytest.fail("Changed late measurements")
    assert sum(r["correct"] for r in rows) == 26460
    assert sum(r["verified"] for r in rows) == 2100
    for row in rows:
        assert row["ties"] == []
        assert row["copy_misses"] == row["correct"]
        assert row["external_misses"] == row["one_sum_misses"] == row["verified"]


@pytest.mark.parametrize("r", [2, 4, 6])
@pytest.mark.parametrize("parity", [1, -1])
def test_reachable_and_invisible(r, parity):
    # Construct the signed internal permutation independently of the reader.
    eye = np.eye(3 * r, dtype=int)
    rot = np.zeros_like(eye)
    for i in range(3):
        for j in range(0, r, 2):
            a = i * r + j
            b = ((i + parity) % 3 if j == 0 else i) * r + j + 1
            rot[b, a] = 1
            rot[a, b] = -1
    assert np.array_equal(rot @ rot, -eye)
    rep = np.eye(3, dtype=int).repeat(r, axis=0)
    basis = np.hstack((rep, rot @ rep))
    adj, scale = power.metric(r, parity)
    assert np.array_equal((basis.T @ basis) @ adj, scale * np.eye(6, dtype=int))
    z = basis @ np.arange(6)
    data = basis.T @ z
    assert data @ adj @ data == scale * (z @ z)
    # A single sum loses directions even in the reachable span.
    missed = (r * eye - rep @ rep.T) @ basis
    assert np.any(missed) and not np.any(rep.T @ missed)
    silent = scale * eye - basis @ adj @ basis.T
    assert np.trace(silent) == scale * (3 * r - 6)
    assert np.any(silent) != (r == 2)
    assert not np.any(rep.T @ silent)
    assert not np.any(rep.T @ rot @ silent)
    assert np.array_equal(silent @ rot, rot @ silent)


def test_ties_and_errors():
    u = np.zeros((4, 1, 3), dtype=object)
    m = u.copy()
    order = np.array([1])
    assert power.divisors(5, order, u, m) == [None]
    u[0, 0, 0] = 1
    with pytest.raises(ValueError, match="Inconsistent"):
        power.divisors(5, order, u, m)
    with pytest.raises(ValueError, match="Nonintegral"):
        power.exact(np.array([2, 4, 5]), 2)
