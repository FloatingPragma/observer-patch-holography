"""Reference contacts, held phase and independent ordered-moment checks."""

from math import exp, pi, sqrt

import numpy as np
import pytest
from scipy.special import ndtr

from . import wick_contact as w
from .test_motion import same, saved


def test_read_then_open():
    result = w.make()
    same(result, saved("wick_contact"))
    assert result["source_phase"] == saved("wick_contact_signs")["key"]
    assert result["resolved_fourth"] == 110
    assert result["resolved_by_contact"][8:10] == [10, 10]
    assert result["fourth_forecast_error"] < 0.000111
    assert result["square_forecast_error"] < 5.3e-7
    assert result["stationary_pilot_error"] < 2.16e-6
    assert result["settings"] == 2422


def test_independent_pulse_moments():
    # Work on the signed incidence, differentiate the ordered vacuum
    # characteristic, and retain the actual mean centring errors.
    data = saved("wick_contact_signs")
    survey = saved("phase_chart")["support"]
    c = np.zeros((len(survey["field"]), len(survey["areas"])))
    for i, (*_, f, g) in enumerate(survey["field"]):
        c[i, f] = 1
        if g >= 0:
            c[i, g] = -1
    a = np.asarray(survey["areas"])
    inc = np.zeros((8, len(a)))
    for i, (_, f, g) in enumerate(survey["links"]):
        inc[i, f] = 1
        inc[i, g] = -1
    assert np.array_equal(a[1:3], [1, 1])
    b = np.array(data["weights"])
    x = b @ inc
    local = np.vstack([np.eye(3)[1] - 1 / 3, np.eye(3)[1] - 1 / 3])
    np.testing.assert_allclose(x[8, :3], local[0])
    np.testing.assert_allclose(x[9, [0, 2, 3]], local[1])
    np.testing.assert_allclose(x[10:, :6], np.eye(6) - 1 / 6)
    assert not x[:, 6:].any()
    y = np.zeros_like(x)
    raw = w.complex_sign(data["ordered"])
    # Exact means on this pilot from the separate inner inversion.
    from . import packet_audit

    _, (_, _, _, held, _) = packet_audit.instrument(saved("outer_returns"))
    ref = w.ip.means(saved("inner_pilots")["pilots"]["P"])
    delta = (held["P"][:5] - ref[:5, :8]) @ b.T / 3
    assert np.max(abs(delta)) < 2.001e-7
    t = np.arange(-2, 3) * w.H
    q = w.complex_sign(data["calibration"])
    c2 = np.array([0.5, -8, 15, -8, 0.5]) / (12 * w.H**2)
    c4 = np.array([0.5, -2, 3, -2, 0.5]) / (12 * w.H**4)
    control = (c2 + 1j * np.asarray(data["key"])[:, None] * c4) / np.r_[
        q[:2].real[::-1], 1, q[:2].real
    ]
    control /= abs(control).sum(axis=1, keepdims=True)
    bank = np.vstack([np.eye(5)[2], np.eye(5)[3], control, np.zeros(5)])
    chi = np.exp(1j * t * delta[0, 1] - t**2)
    for n in range(5):
        v = np.sum(x * x + y * y, axis=1)[:, None]
        assert v.max() < 2.8
        z = (x - 1j * y) @ inc[1]
        m = delta[n, :, None] + 1j * t * z[:, None]
        calc = np.stack(
            [
                ((f * chi) @ bank.T) / w.R**r
                for f, r in [(m, 1), (m**2 + v, 2), (m**4 + 6 * m**2 * v + 3 * v**2, 4)]
            ],
            axis=-1,
        )
        assert abs(calc - raw[n]).max() < 1e-9
        y += x / (3 * a)
        x -= y @ c.T @ c / 3


def test_spoof_and_stationary_control():
    d = saved("wick_contact_signs")
    v = np.array(d["ordered"], object)
    v[:, 9, [2, 3]] = v[:, 9, [3, 2]]
    d["ordered"] = v.tolist()
    with pytest.raises(AssertionError):
        w.decode(d)
    d = saved("wick_contact_signs")
    d["ports"].reverse()
    with pytest.raises(AssertionError):
        w.decode(d)
    d = saved("wick_contact_signs")
    d["controls"][1] = d["controls"][0]
    with pytest.raises(AssertionError):
        w.decode(d)
    # A true analytic pulse passes the zero-curvature identity.
    t = np.arange(4)
    v = 1 / (3 + (1 + 0.3j * t) ** 2)
    assert max(abs(np.diff(1 / v, n=3))) < 1e-12


def test_reference_tail():
    u = 15.9999 / sqrt(2.8)
    moment = 2 * ndtr(-u)
    for r, limit in enumerate([6e-10, 9e-9, 1.5e-7, 2.4e-6], 1):
        moment = (2 * r - 1) * moment + 2 * u ** (2 * r - 1) * exp(-u * u / 2) / sqrt(
            2 * pi
        )
        assert sqrt(moment) * 2.8 ** (r / 2) * 1.000001 < limit


def test_restored_error():
    # Norm-one arms, including the original-port attenuation.
    eps, v, d = 2e-9, 2.8, 2.01e-7
    first = 16 * eps + 6e-10 + d
    second = 16**2 * eps + 9e-9 + 2 * d * sqrt(v) + d * d
    fourth = (
        16**4 * eps
        + 2.4e-6
        + 4 * d * sqrt(15 * v**3)
        + 6 * d * d * sqrt(3 * v**2)
        + 4 * d**3 * sqrt(v)
        + d**4
    )
    v_error = 16**2 * eps + 9e-9 + d * d
    z = 2.4
    z_error = (first / w.H + z * eps) / 0.569
    assert z_error < 6e-7 and v_error < 5.3e-7
    calibration = eps + 2e-14
    square = 10 * (second + v_error + (v + v_error) * eps)
    square += 10 * calibration * (2 * w.H * z) ** 2 + 2 * z * z_error
    fourth = 10 * (
        fourth
        + 6 * ((v + v_error) * second + v_error * sqrt(3 * v * v))
        + 3 * ((v + v_error) ** 2 * eps + (2 * v + v_error) * v_error)
    )
    fourth += 10 * calibration * (2 * w.H * z) ** 4 + 4 * z**3 * z_error
    assert square < w.DU and fourth < w.DB
