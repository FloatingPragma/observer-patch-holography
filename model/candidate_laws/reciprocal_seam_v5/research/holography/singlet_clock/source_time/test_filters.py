"""Check the charged inverse and the held responses of two independent signals."""

import numpy as np
import pytest

from ...seeded_replay import check_draws
from . import audit, filters, flight, invariant


def test_reproduction():
    check_draws(invariant.observations(), filters.experiment_data(),
                "2a90f52ceca031a79e465f2963bd5977961350694c3b97cabfd7f499fcd98864")


def test_unresolved():
    gap = invariant.Survey((.1, .2), (0., .03), (0., 90.), .01)
    with pytest.raises(ValueError, match="Unresolved normalization"):
        invariant.predict(gap, gap)


def test_predictions():
    data = invariant.observations()
    ordinary = audit.observations()
    failures, error, widths = invariant.check(data, ordinary)
    assert len(failures) == 45 and error < 1.46e-6
    assert widths[0] < .006 and widths[1] < .067
    # Open the words and verify the actual coverage, independent of the fit.
    for key, measured, predicted, lines, clock in invariant.forecast(data, ordinary):
        name, axis, setting = key
        m = filters.paired.filt(filters.paired.turns()[name])
        d2 = abs(np.linalg.det(m))**2
        u = flight.bias(setting)*np.eye(3)[flight.sky.AXES.index(axis)]
        density = filters.paired.prep(u)
        p = np.trace(m @ density @ m.conj().T).real
        p0 = np.linalg.norm(m)**2/2
        # A unit pass probability can round just past one in the trace.
        assert -8*np.finfo(float).eps <= p <= 1+8*np.finfo(float).eps
        p = np.clip(p, 0., 1.)
        assert measured.passes[0] <= p <= measured.passes[1]
        assert (key in failures) == (abs(p-p0) > 1e-10)
        g = d2*(1-u@u)
        assert measured.square[0] <= g <= measured.square[1]
        for exact, held, forecast in zip((g/4, (2*d2-g)/4), lines[:2], predicted[:2], strict=True):
            assert held[0] <= exact <= held[1]
            assert forecast[0] <= exact <= forecast[1]
        assert lines[2][0] <= 0 <= lines[2][1]
        a = np.sqrt(1-u@u)
        assert clock[0] <= a <= clock[1] and predicted[2][0] <= a <= predicted[2][1]
        assert predicted[3][0] <= a*p0/p <= predicted[3][1]


@pytest.mark.parametrize("word", filters.paired.turns().values())
def test_maps(word):
    # The ignored electric phase of the neutral transfer must be common.
    m = filters.transmitted(word)
    ref = filters.paired.filt(word)
    phase = np.vdot(m, ref)/np.vdot(m, m)
    np.testing.assert_allclose(m*phase, ref, rtol=0, atol=1e-12)
    assert abs(abs(phase)-1) < 1e-12
    j = filters.paired.joint(word)
    expected = np.kron(m, m)
    unit = np.vdot(expected, j)/np.vdot(expected, expected)
    np.testing.assert_allclose(expected*unit, j, rtol=0, atol=2e-12)
    assert abs(abs(unit)-1) < 2e-12
