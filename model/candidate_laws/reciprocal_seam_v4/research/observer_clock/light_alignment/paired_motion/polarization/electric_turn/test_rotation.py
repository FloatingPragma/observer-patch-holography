"""Check the real prediction, spinor reading and finite transport error separately."""

import numpy as np
import pytest
from scipy.linalg import expm

from .. import loop, transport
from . import pulse, rotation


def test_forecast_in_arbitrary_finite_frames():
    rng = np.random.default_rng(116)
    for i in range(20):
        # A three-frame in the four real components of the transfer.
        frame, _ = np.linalg.qr(rng.normal(size=(4, 3)))
        rays = rotation.bearings() if i == 0 else rng.normal(size=(6, 3))
        rays /= np.linalg.norm(rays, axis=1)[:, None]
        maps = [np.array([[a+1j*b, c+1j*d], [c-1j*d, -a+1j*b]])
                for a, b, c, d in rays @ frame.T]
        forecast = rotation.forecast(rays)
        np.testing.assert_allclose(rotation.difference(maps), forecast, atol=1e-13, rtol=0)
        if i == 0:
            np.testing.assert_allclose(forecast, rotation.IDEAL, atol=1e-13, rtol=0)


def test_current_perturbation_and_finite_angles():
    p = loop.three()
    q = p.operator()
    s, t = pulse.ends(p)
    bounds = pulse.error(p)
    for v in rotation.bearings():
        x = np.tile(p.positions @ v, 8)
        prior = None
        for m in (0., .011, rotation.CAP):
            h = transport.hamiltonian(q, (-m, m))
            u = expm(-1j*h.toarray())
            current = 1j*t.conj().T @ (u*(x[None, :]-x[:, None])) @ s
            if prior is None:
                prior = current
            assert np.linalg.norm(current-prior, 2) <= bounds["first"]*m**2/6+1e-15
            assert np.linalg.norm(rotation.slope(p, h, v)-current*pulse.PITCH/3, 2) < bounds["slope"]


def test_frozen_calibration_and_negative_control():
    matrix = np.array([[.008, -.001, 0.], [0., .006, .001], [.001, 0., .007]])
    vals, basis = np.linalg.eigh(matrix.T @ matrix)
    cal = dict(transform=(basis/np.sqrt(vals)) @ basis.T, radius=np.full((3, 3), 1e-9))
    limit = rotation.bound(loop.three(), cal)
    for flag in (False, True):
        inputs, strengths, directions = rotation.settings(cal, flag)
        np.testing.assert_allclose(np.linalg.norm(inputs, axis=1), 1., atol=1e-13)
        np.testing.assert_allclose(np.linalg.norm(inputs @ matrix.T, axis=1), strengths)
        forecast = rotation.forecast(directions)
        if flag:
            np.testing.assert_allclose(forecast, rotation.IDEAL, atol=1e-13)
        else:
            assert np.max(abs(forecast-rotation.IDEAL)-limit["width"]) > .01
    cal["transform"] *= 50
    with pytest.raises(ValueError):
        rotation.bound(loop.three(), cal)
