"""Check the absolute scale estimates independently of any supplied durations."""

import numpy as np
import pytest

from . import exposure


def test_quadratic_preserves_unbounded_and_disconnected_sets():
    assert exposure.cover(0., 0., 1., 1.) == [[0., None]]
    # Each mean alone is below the cutoff. With opposite signs, an
    # intermediate positive ratio can nevertheless be ruled out.
    pieces = exposure.cover(3.5, -3.5, 1., 1.)
    assert len(pieces) == 2
    assert pieces[0][0] == 0. < pieces[0][1] < 1.
    assert 1. < pieces[1][0] and pieces[1][1] is None
    assert exposure.cover(10., -10., 1., 1.) == []


@pytest.mark.parametrize('k', [0., .1, 1., 10., 500.])
def test_enclosure_against_exact_data(k):
    cover = exposure.cover(100.*k, 100., 1., 1.)
    assert len(cover) == 1
    start, end = cover[0]
    assert 0. <= start <= k <= end
    for value in (start, end):
        if value > 0.:
            residual = (100.*k-100.*value)**2-exposure.Z**2*(1+value**2)
            assert residual >= -1.e-7


def test_noise_bound_is_a_single_reading():
    n = 20
    interval = np.zeros((n, 3, 3))
    interval[:, 0] = [3., 4., 0.]
    interval[:, 1] = [0., 10., 100.]
    interval[:, 2] = [0., 2.5, -2.]
    covariance = np.tile(np.diag([1., 2., 3.]), (n, 1, 1))
    result = exposure.read(interval, covariance, False)
    assert result['impulse'] == pytest.approx(8.*n)
    assert result['force'] == pytest.approx(2.*n)
    assert result['estimate'] == pytest.approx(4.)
    assert result['bound'] == pytest.approx(1.64*n)
    assert exposure.read(interval, covariance, True)['estimate'] is None
    with pytest.raises(ValueError):
        exposure.read(interval, covariance*0, True)


def test_control_whitening():
    lengths = np.array([4, 1])
    raw = np.ones((3, 2, 3, 3))
    raw[:, :, 0] += 2.
    cov = np.tile(np.diag([1., 2., 3.]), (3, 1, 1))
    result = exposure.calibration(raw, cov, lengths)
    assert result['repeat']['df'] == result['surface']['df'] == 18
    assert result['repeat']['total'] == pytest.approx(6.)
    expected = 3*sum((2-n)**2/(3+n*s) for n in lengths for s in (1, 2, 3))
    assert result['surface']['total'] == pytest.approx(expected)


def test_gain_bounds_and_unresolved_force():
    strong = dict(impulse=250., force=50., absolute=300., pairs=44, bound=5.)
    weak = dict(strong, force=.001)
    assert exposure.sensitivity(weak, .1) == [[0., None]]
    with pytest.raises(ValueError):
        exposure.sensitivity(strong, -.001)
    # Any allowed fixed corrections leave the ellipse inside this enclosure.
    lo, hi = exposure.sensitivity(strong, .1)[0]
    for x in np.linspace(220., 280., 11):
        inner = exposure.cover(x, 50., 6*44*1.1**2, 5.)
        assert lo <= inner[0][0] and hi >= inner[-1][1]
    assert exposure.sensitivity(strong, .9)[0][0] == 0.
