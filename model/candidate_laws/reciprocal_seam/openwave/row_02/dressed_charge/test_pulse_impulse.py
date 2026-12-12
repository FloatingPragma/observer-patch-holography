"""Independent same-packet impulse, support and null controls."""

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import pulse_impulse as m


def test_independent_half_exchange_reads_current_for_mixed_input():
    _, v = m.pulse.flight(.5, 1.)
    n = len(v)
    for k in (-.5, 0., .5):
        phase = np.exp(1j*k*np.arange(n))
        actual = m.halves(v, phase)
        expected = np.zeros(3)
        f = phase[:, None]*v
        for offset in (0, 1):
            pairs = np.diff(np.eye(n), axis=0)[offset::2]
            out = expm((-1j*np.pi/4)*(pairs.T@pairs))@f
            ix = np.arange(offset, n-1, 2)
            expected[0] += np.linalg.norm(out[ix+1])**2/2
            expected[1] += np.linalg.norm(out[ix])**2/2
            if offset:
                expected[2] += np.linalg.norm(out[[0, -1]])**2/2
        np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-13)
        assert abs(actual[0]-actual[1]-np.vdot(f[:-1], f[1:]).imag) < 1e-13


def test_same_charge_matched_pulse_and_energy_control():
    assert m.store()
    results = m.run()
    for row in results:
        assert row["mismatch"] < row["mismatch_error"]
        assert abs(row["inverse"]-row["from_positions"]) < row["inverse_error"]+m.EPS
        assert row["field"][0] < 1/12 < row["field"][1]
        assert abs(row["extra"]) < row["extra_error"] < .00002
        assert abs(row["shifted"]-m.OFFSET) < row["extra_error"]
        flat = m.recover(row["counts"], 238, 238)
        assert flat["extra"] < -.03
    assert max(r["inverse"] for r in results) < -.04
    assert results[-1]["inverse"]+.06 < results[2]["inverse"]
    _, launch = m.pulse.flight(.5, 1., 0)
    assert np.vdot(launch[:-1], launch[1:]) == 0


def test_matching_counts_require_all_idle_and_odd_results():
    data = m.acquire(.5, .5, 2)
    data["kicks"][0][2] -= 1
    with pytest.raises(ValueError, match="Incomplete"):
        m.recover(data, 238, 235)
    data["kicks"][0][2] += 1
    data["populations"][1] = 0
    with pytest.raises(ValueError, match="odd"):
        m.recover(data, 238, 235)
