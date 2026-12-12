"""Cross-check the moving inverse, sampled clock and withheld standing comparison."""

from math import hypot, pi, sqrt

import numpy as np
from numpy.testing import assert_allclose as close
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    alternating_source as source, band_clock as clock, band_edge as e,
)


def test_fourier_counter_against_every_arm_duration():
    size = 16
    lines = [-.61, .28, 1.37]
    durations = np.arange(size)
    actual = np.zeros(size)
    predicted = np.zeros(size)
    for x in lines:
        # Wait at the first contact, release for the last t statements.
        amplitudes = np.exp(-1j*clock.STEP*x*durations)/sqrt(size)
        actual += abs(np.fft.ifft(amplitudes, norm="ortho"))**2
        predicted += clock.kernel(durations-x*clock.STEP*size/(2*pi), size)
    close(actual, predicted, atol=1e-14)
    draws = clock.sample_bins(lines, np.random.default_rng(126), size=size)
    close(np.bincount(draws, minlength=size)/len(draws), actual/len(lines), atol=.007)
    with pytest.raises(ValueError):
        clock.sample_bins(lines, np.random.default_rng(1), size=7)


def test_counter_abstains_instead_of_splitting_an_unresolved_line():
    assert clock.tail_bound() < .005
    data = np.zeros(clock.SHOTS, dtype=int)
    with pytest.raises(ValueError, match="Resolved"):
        clock.recover(data, 2)
    with pytest.raises(ValueError, match="complete"):
        clock.recover(data[:-1], 1)
    with pytest.raises(ValueError, match="Outside"):
        clock.recover(data+clock.TICKS//2, 1)
    with pytest.raises(ValueError, match="bandwidth"):
        e.measured_matrix([0, 0, 0], 4)


def by_swaps(squares, gain):
    """Build the whole graph operator without the tridiagonal expression."""
    n = len(squares)
    u = np.eye(n)
    h = np.diag((np.array(squares)-squares[0])/36)
    for j in range(1, n):
        perm = u.copy()
        perm[[j, j-1]] = perm[[j-1, j]]
        h += gain/2*(u-perm)
    return h


@pytest.mark.parametrize("gain", [.5, 1., 1.25])
def test_exact_open_boundary_pairing(gain):
    for n in (2, 4, 8, 24, 66):
        squares = source.verify(*source.source(n))[2]
        assert all(x-squares[0] == -3*(j % 2) for j, x in enumerate(squares))
        moving = np.hypot(1/24, gain*np.sin(pi*np.arange(1, n//2)/n))
        surface = -gain/2+np.array([-1, 1])*hypot(gain/2, 1/24)
        prediction = gain-1/24+np.sort(np.r_[-moving, moving, surface])
        close(np.linalg.eigvalsh(by_swaps(squares, gain)), prediction, atol=2e-14)


def test_motion_only_and_independent_echo():
    result = e.run()
    for trial in result["moving"]:
        fit, j = trial["estimate"], trial["gain"]
        for key, value in [("edge", 1/24), ("inertia", 1/(24*j*j)),
                           ("speed2", j*j), ("center", j-1/24)]:
            lo, hi = fit[key]
            assert lo < value < hi
        assert trial["held"] == 63
        assert len(trial["pitch_misses"]) == 61
        assert fit["edge"][1]-fit["edge"][0] < .00049
        readings = np.array(trial["readings"])
        actual = np.linalg.eigvalsh(by_swaps(source.verify(*source.source())[2], j))
        assert np.max(abs(actual-readings)) < trial["error"]
        # The stationary reference and any common work offset are absent from the input.
        shifted = e.infer(readings[list(trial["fitted"])]+17, trial["error"], 66)
        close(shifted.edge, fit["edge"])
        close(shifted.center, np.array(fit["center"])+17)
    assert 0 < 1/24-result["echo"][0] < 4e-7
    assert 0 < result["echo"][1]-1/24 < 4e-7
    assert result["half_gain_leakage"][3] > .2
    with pytest.raises(ValueError, match="slopes"):
        e.infer([1., 1., 1.], 0., 66)


def test_no_gap_input_in_the_held_stationary_echo():
    squares = source.terminated_squares()
    # Direct readout at successive times from all nine positions.
    h = by_swaps(squares, 1.)
    r = np.array([1., 0, -1, 0, 1, 0, -1, 0, 1])/sqrt(5)
    close(h @ r, r/2)
    clock = e.standing_reader(squares, 1.)
    z = (clock[..., 0]-clock[..., 1]) @ np.array([1, 1j])
    close(z, np.exp(-2j*e.DELAYS/72), atol=1e-9)
    close(clock[..., 2], 0., atol=1e-19)
    # Independent antisymmetric two-copy plane gets the same relative phase.
    u = np.sin(pi*np.arange(1, 10)/10)
    v = u*(-1.)**np.arange(9)
    plane = np.column_stack((u, v))/sqrt(5)
    for n in range(6):
        w = expm((-1j*2**n/3)*h)
        close((r @ w @ r)**2 / np.linalg.det(plane.T @ w @ plane), z[n], atol=1e-12)
    with pytest.raises(ValueError):
        e.invert_echo(np.ones_like(clock))
