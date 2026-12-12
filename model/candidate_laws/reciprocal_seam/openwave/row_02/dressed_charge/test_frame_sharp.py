"""Audit the two physical loading times, including rejected trials."""

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import frame_sharp as s


def test_cue_and_free_clock():
    for k in (0, 1):
        p, _, d = s.op.arms.copies()[k]
        w, f = (a.copy() for a in s.op.blank())
        assert s.op.arms.book(w, f, d[0], p[0]) == -9
        assert w[p[0]] == 5 and w[d[0]] == 0
    np.testing.assert_allclose(s.clock(), np.exp(-1j*s.DELAYS/3), rtol=0, atol=1e-10)


def test_same_live_pair_propagation():
    a, b = [s.op.hamiltonian(k) for k in (0, 1)]
    h = np.kron(a, np.eye(10))+np.kron(np.eye(10), b)
    # Keep both exits vacant on the joint 100-position space, with neither
    # a fitted decay rate nor a projection on an assumed stationary state.
    step = expm(-2j*h)
    step[9::10] = 0
    step[90:] = 0
    live = np.linalg.matrix_power(step, s.op.CHECKS)[:, 0]*np.exp(1j/6)
    late = np.eye(100)[:, 0]
    ledger = s.ledger((0, 1))
    for j in (0, 1, 5):
        phase = expm(-1j*h*(int(s.DELAYS[j])/3))
        early = phase@live
        for port, axis in enumerate((1, 1j)):
            raw = [np.linalg.norm(early+sign*axis*late)**2/4 for sign in (+1, -1)]
            np.testing.assert_allclose(ledger[j, port], raw+[1-sum(raw)], rtol=0, atol=1e-10)


def test_independent_frequency_bounds():
    row = s.readout()
    assert row["tick"][0] < 1/3 < row["tick"][1]
    result = row["energy"]
    for key, slots in list(s.CASES.items())[1:]:
        data = np.array(row["records"][key])
        x, y = ((data[:, :, 0]-data[:, :, 1])/s.TRIALS).T
        z = x+1j*y
        count = len(slots)
        expected = np.exp(1j*count*(1-s.DELAYS-6*s.op.CHECKS)/12)/5**count
        ledger = s.ledger(slots)
        a, b = (ledger[..., 0]-ledger[..., 1]).T
        np.testing.assert_allclose(a+1j*b, expected, rtol=0, atol=1e-9)
        np.testing.assert_allclose(z, expected, rtol=0, atol=s.ALLOWANCE)
        np.testing.assert_allclose(ledger[..., 2], (1-5.**-count)/2, rtol=0, atol=1e-9)
        lo, hi = result[key]
        assert lo < count/4 < hi and hi-lo < 4e-5
    assert row["prediction"][0] < .5 < row["prediction"][1]


def test_falsifiers():
    for j, gain in ((1, 1), (0, 2)):
        overlap, live = s.setting(0, j, gain)
        assert np.max(abs(overlap)) < 1e-12 and live < 1e-24
    data = np.array(s.readout()["records"]["both"])
    with pytest.raises(ValueError, match="complete"):
        s.frequency(data[..., :2])
    data[-1] = data[-1, :, [1, 0, 2]].T
    with pytest.raises(ValueError, match="constant"):
        s.frequency(data)
    data[-1] = (s.TRIALS//4, s.TRIALS//4, s.TRIALS//2)
    with pytest.raises(ValueError, match="Unresolved"):
        s.frequency(data)
