"""Check bearings, screen projection, and the independent ray-deviation equations."""

import json
from math import asin, cos, sqrt, tan

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from . import sky_shape as g
from ..row_26.history_check import compare


def test_sky():
    compare(g.read(), json.loads(g.OUT.read_bytes()))
    n = g.sky()
    z = g.observed(n, 0.0)
    # Direct Doppler-normalized directions, independent of chart formula.
    for beta in (-0.85, 0.1, 0.6, 0.9):
        p = n.copy()
        p[:, 0] = (p[:, 0] - beta) / sqrt(1 - beta**2)
        p /= np.linalg.norm(p, axis=1)[:, None]
        x = (p[:, 0] + 1j * p[:, 1]) / (1 - p[:, 2])
        assert np.max(abs(g.observed(n, beta) - x)) < 1e-13
        assert abs(g.ratio(x) - g.ratio(z)) < 1e-13
        for skew in (0.01, 0.01j):
            # A fixed shear in the boosted chart gives different finite
            # displacements on different quadrilaterals. At .9 the original
            # .01 floor fails. Keep that upper bound as a regression.
            displacement = abs(g.ratio(x + skew * x.conj()) - g.ratio(z))
            if beta == 0.9:
                assert 0.0093 < displacement < 0.0095
            else:
                assert displacement > 0.018


def jacobi(q, a, b, s):
    impact = a * s / sqrt(1 - 2 * q / a)

    def equation(r, fields):
        x, u, y, v = fields
        k = 3 * q * impact**2 / r**5
        speed = sqrt(1 - (1 - 2 * q / r) * impact**2 / r**2)
        return np.array([u, k * x, v, -k * y]) / speed

    slope = 1 / sqrt(1 - 2 * q / a)
    path = solve_ivp(
        equation, (a, b), [0, slope, 0, slope], method="DOP853", rtol=1e-12, atol=1e-14
    )
    assert path.success
    return path.y[::2, -1]


def test_two_screen_axes_and_sign():
    for a, b, s in [(1.5, 2.5, 0.5), (1.0, 2.0, 0.83), (2.0, 2.3, 0.3)]:
        for q in [-0.04, 0.0, 0.01, 0.18]:
            values = g.shell(q, a, b, s)
            assert (
                np.max(
                    abs(jacobi(q, a, b, s) - [values["in_plane"], values["transverse"]])
                )
                < 1e-10
            )
            if q:
                assert q * values["log_shape"] > 0
        zero = g.shell(0, a, b, s)
        assert abs(zero["log_shape"]) < 1e-12
        length = sqrt(b * b - a * a * s * s) - a * sqrt(1 - s * s)
        assert abs(zero["in_plane"] - length) < 1e-11
        with pytest.raises(ValueError):
            g.shell(a, a, b, s)


def test_weak_source_and_projected_screen():
    for a, b, s in [(g.A, g.B, g.SINE), (1.0, 2.0, 0.72), (2.0, 2.6, 0.1)]:
        slopes = g.slopes(a, b, s)
        h = 0.00002
        lo, hi = (g.shell(q, a, b, s) for q in [-h, h])
        for k, d in slopes.items():
            assert abs((hi[k] - lo[k]) / (2 * h) - d) < 2e-9
        half_angle = (asin(s) - asin(a * s / b)) / 2
        assert abs(slopes["log_shape"] - tan(half_angle) * slopes["bend"]) < 1e-13
        # Omitting the screen projection manufactures an anisotropy even in flat space.
        assert 1 / cos(asin(a * s / b)) > 1.001


def test_handedness_and_origin():
    # Compare with a projective boost, including complex orientation.
    for last in [7, 8]:
        z = g.observed(g.sky(last), 0.0)
        transformed = (3 * z - 1) / (3 - z)
        assert np.max(abs(transformed - g.observed(g.sky(last), 0.6))) < 1e-13
        assert abs(g.ratio(z) - g.ratio(z * np.exp(1j * np.pi / 3))) < 1e-13
        assert (abs(g.ratio(z) - g.ratio(z.conj())) > 1.0) == (last == 8)
    c = g.current_comparison()
    assert abs(c["direct"] + 0.25344490916761514) < 1e-13
    assert abs(c["rolled"] + 0.2042214452962136) < 1e-13
    assert abs(c["ring_shift"] - c["direct"]) > 2 * c["rounding_bound"]


def test_cross_image():
    for q in (-0.03, 0, 0.01, 0.08):
        data = g.shell(q)
        image = complex(*data["image_ratio"])
        assert abs(np.arcsinh(image.imag / image.real) - data["log_shape"]) < 1e-14
        z = 0.001 * g.cross(data["log_shape"])
        assert abs(g.ratio((3 * z - 1) / (3 - z)) - image) < 2e-12
    h = 1.0e-5
    slope = (g.shell(h)["image_ratio"][1] - g.shell(-h)["image_ratio"][1]) / (2 * h)
    assert abs(slope - 2 * g.slopes()["log_shape"]) < 1e-9
