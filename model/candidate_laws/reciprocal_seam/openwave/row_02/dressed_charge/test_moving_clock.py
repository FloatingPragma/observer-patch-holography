"""Audit charge transport and the independent phase reader on the open path."""

from math import asin, cos, exp, hypot, pi, sin, sqrt

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    moving_clock as clock,
)


@pytest.mark.parametrize("gain", (1, .5))
def test_local_calibration_and_open_ends(gain):
    reader = clock.Reader()
    x = np.arange(66)
    adjacency = np.eye(66, k=1)+np.eye(66, k=-1)
    h = np.diag((-1.)**x/24) + gain*(np.diag(adjacency.sum(axis=1))-adjacency)/2
    for rank in clock.RANKS:
        p = pi*rank/66
        g = gain*sin(p)
        energy = hypot(g, 1/24)
        assert abs(g*sin(3*energy)**2/energy) > .01
        assert g/(2*energy) > .247
        for sign in (-1, 1):
            ray = clock.calibrate(sign*rank, gain, reader)
            reduced = np.array([[1/24, sign*g], [sign*g, -1/24]])
            np.testing.assert_allclose(reduced @ ray, sign*energy*np.array(ray), atol=1e-12)
            history = clock.release(sign*rank, gain, ray)
            propagated = expm(-4j*h) @ history[0]
            np.testing.assert_allclose(propagated, np.exp(-4j*gain)*history[-1], atol=1e-12)
            arrived = abs(propagated[33:])**2-abs(history[0, 33:])**2
            velocity = gain*g*cos(p)/energy
            assert abs(sum(arrived)*66/4 - velocity) < 1e-11
            block = history[:, clock.WINDOW]
            bulk = block[0]*np.exp(-1j*sign*energy*clock.TIMES[:, None])
            assert sqrt(33)*np.max(abs(block-bulk)) < clock.boundary()
        data = clock.panel(rank, gain, reader)
        assert abs(data["energy"]-energy) < 1e-11
        assert abs(data["omega"]-(energy-p*velocity)) < 1e-11
        assert abs(data["speed_squared"]-gain**2*sin(2*p)/(2*p)) < 1e-11


def test_blind_ray_inversion_on_a_different_stagger(monkeypatch):
    x = np.arange(66)
    h = np.diag(-.08*(-1.)**x)-.5*(np.eye(66, k=1)+np.eye(66, k=-1))
    h[0, 0] -= .5
    h[-1, -1] -= .5
    monkeypatch.setattr(clock.arm, "spectrum", lambda gain: np.linalg.eigh(h))
    result = clock.panel(11, 1, clock.Reader())
    assert abs(result["energy"]-hypot(.08, .5)) < 1e-11
    assert abs(result["speed"]-.5*cos(pi/6)/hypot(.08, .5)) < 1e-11


def test_signed_counts_and_common_speed_exclusion():
    err = .00004
    assert 2*984*exp(-2*clock.SHOTS*err**2) < .01
    a = .00284
    assert .5*asin(sqrt(2)*(err+1e-10)/.01) < a
    assert 2*a + 33*err < .0071
    assert asin((2*a+a*a)/.247)+asin(2*sqrt(2)*err/.47) < .024
    assert .006+.0071*pi/3 < .014
    sampled = clock.Reader(np.random.default_rng(50175019))
    for gain in (1, .5):
        edges, speeds = [], []
        for rank in clock.RANKS:
            ideal = clock.panel(rank, gain, clock.Reader())
            data = clock.panel(rank, gain, sampled)
            for name, tol in zip(("p", "energy", "speed", "omega"), (.024, .006, .0071, .014)):
                assert abs(ideal[name]-data[name]) < tol
            p, e, v, w = (data[key] for key in ("p", "energy", "speed", "omega"))
            edges.append([sqrt((e+s*.006)*(w+s*.014)) for s in (-1, 1)])
            speeds.append([(e+s*.006)*(v+s*.0071)/(p-s*.024) for s in (-1, 1)])
        assert edges[0][1] < edges[-1][0]
        assert speeds[1][0] > speeds[-1][1]
    assert sampled.failed > sampled.accepted == 984*clock.SHOTS


def test_detector_needs_a_resolved_relative_phase():
    z = np.zeros((13, 6), complex)
    with pytest.raises(ValueError, match="trackable"):
        clock.follow(z, .5)
    z[:] = 1
    z[1, 0] = -1
    with pytest.raises(ValueError, match="phase branch"):
        clock.follow(z, .5)
