"""Coincidence, paired probe resolution and a conformal control at fixed centre."""

import json
from math import pi

import numpy as np
import sympy as sp

from . import ball_metric as b


def test_excess_and_coincidence():
    x = sp.Matrix(sp.symbols("x:4"))
    y = sp.Matrix(sp.symbols("y:4"))
    m = sp.diag(1, *([sp.Rational(1, 3)] * 3))
    p = (x.T * m * x)[0]
    q = (y.T * m * y)[0]
    # Independent symbolic difference of the two untagged products.
    k = (x.T * m * y)[0] + ((1 - p) * (1 - q) - (1 + p) * (1 + q)) / 4
    assert sp.expand(k + ((x - y).T * m * (x - y))[0] / 2) == 0
    assert k.subs(dict(zip(y, x, strict=True))).expand() == 0
    assert sp.Matrix(4, 4, lambda i, j: sp.diff(k, x[i], y[j])) == m
    eta = sp.diag(-1, 1, 1, 1)
    s = ((x - y).T * eta * (x - y))[0]
    # Inverse normalized covariance * gain product. The mixed term has order six.
    v = sp.Symbol("v")
    slope = -4 * sp.pi**2 * s**2 * k
    scaled = slope.subs({yi: xi + v * (yi - xi) for xi, yi in zip(x, y, strict=True)})
    assert sp.factor(scaled - v**6 * slope) == 0


def test_control_ricci():
    # Compute Ricci from the connection directly at the origin. Linear and
    # constant parts of the conformal gain agree in both arms.
    eta = sp.diag(-1, 1, 1, 1)
    a = sp.Symbol("a", positive=True)
    z = sp.symbols("z:4")
    h = sp.symbols("h:4")
    t = sp.Symbol("t")
    gain = (a + sum(v * x for v, x in zip(h, z, strict=True))) * (
        1 + t * (z[0] ** 2 + sum(x * x for x in z[1:]) / 3)
    )

    def christ(k, i, j):
        return (
            eta[i, j] * eta[k, k] * gain.diff(z[k])
            - int(k == i) * gain.diff(z[j])
            - int(k == j) * gain.diff(z[i])
        ) / gain

    centre = dict.fromkeys(z, 0)

    def diff(k, i, j, order):
        return christ(k, i, j).diff(z[order]).subs(centre).diff(t)

    # Gamma and g at the centre are fixed, so the connection products drop out.
    ric = sp.Matrix(
        4, 4, lambda i, j: sum(diff(k, i, j, k) - diff(k, i, k, j) for k in range(4))
    )
    assert sp.trace(eta * ric) == 0
    assert ric == sp.diag(4, *([sp.Rational(4, 3)] * 3))


def test_ten_directions_and_mesh():
    data = json.loads(b.RAYS.read_bytes())
    probes = np.array(data["directions"])
    for n in b.SIZES:
        bias = 0 if n is None else 1 / (3 * n**2)
        for x in [b.REFERENCE, np.array([0.55, 0.03, -0.12, 0.04])]:
            for y in b.REFERENCE + 0.2 * probes:
                d = x - y
                exact = -0.5 * (d[0] ** 2 + d[1:] @ d[1:] / 3) - bias
                assert abs(b.excess(x, y, n) - exact) < 2e-13
            assert abs(b.excess(x, x, n) + bias) < 2e-13
        q = np.sum(probes[:, 1:] ** 2, axis=1)
        for panel in data["fields"].values():
            vacuum = np.array(panel["readings"])
            for gain in (0, b.CONTROL):
                for step in (0.2, 0.1, 0.05):
                    observed = b.paired(vacuum, probes, step, n, gain)
                    expected = step**2 * (
                        2 * pi**2 * step**2 * (1 - q) * (1 + q / 3)
                        + 4 * pi**2 * bias * (1 - q)
                        + gain * (1 + q / 3)
                    )
                    np.testing.assert_allclose(observed, expected, rtol=0, atol=2e-13)


def test_receipt_and_resolution():
    saved = json.loads(b.OUT.read_text())
    assert saved == b.report()
    for scale, panel in saved["forecasts"].items():
        for gain, observed in panel.items():
            assert observed["inferred_gain_curvature"] == float(gain)
            bias = 0 if scale == "ideal" else 4 * pi**2 / (3 * int(scale) ** 2)
            assert abs(observed["inferred_contact_offset"] - bias) < 6e-12
    assert (1.5 + 0.75) * 17e-5 / (3 * 0.2**2) < b.CONTROL / 2


def test_static_slices_and_residual_floor():
    from flint import arb, ctx

    a = sp.Symbol("a", positive=True)
    q = sp.sqrt(1 - a * a)
    p = ((1 / q - 1) ** 2 + a * a / (3 * q**2)) / 4
    primitive = (4 * a / (3 * q) - sp.asin(a) - 2 * sp.atanh(a) + 2 * a - a * q / 3) / 4
    assert sp.simplify(primitive.diff(a) - a * a * p / q) == 0
    assert primitive.subs(a, 0) == 0
    demanded = sp.pi * (q**-4 - q) / 240
    integral = sp.pi * a**3 * (q**-3 - 1) / 720
    assert sp.simplify(integral.diff(a) - a * a * demanded / q) == 0
    assert integral.subs(a, 0) == 0

    def area(profile, f):
        return -8 * sp.pi * a * a * profile + 24 * sp.pi * q / a * f

    matter = sp.pi**2 * a**4 / (30 * q**4)
    assert sp.simplify(area(demanded, integral) + matter) == 0
    assert sp.limit(area(p, primitive) / a**4, a, 0) == -4 * sp.pi / 15
    with ctx.workprec(128):
        ratios = []
        for x in b.source.CAPS:
            y = arb(x)
            z = (1 - y * y).sqrt()
            f = (4 * y / (3 * z) - y.asin() - 2 * y.atanh() + 2 * y - y * z / 3) / 4
            coeff = ((1 / z - 1) ** 2 + y * y / (3 * z * z)) / 4
            r = (
                arb.pi() ** 2
                * y**4
                / (30 * z**4)
                / (8 * arb.pi() * y * y * coeff - 24 * arb.pi() * z * f / y)
            )
            ratios.append(r)
            assert abs(r - b.cap(x)["required_eta_times_quadratic_gain"]) < 1e-11
        assert ratios[0] > ratios[1] > ratios[2]
        assert (ratios[0] - ratios[2]) / (ratios[0] + ratios[2]) > arb("0.0439")


def test_homogeneous_extension():
    m, t, eta, c = sp.symbols("m t eta c", positive=True)
    gain = m + t * (sp.pi * m**5 / (15 * eta) + c)
    # Fixed cosmological term +3g. Conformal-time covariant components.
    temporal = 3 * (gain.diff(m) ** 2 - 1) / gain**2
    spatial = 2 * gain.diff(m, 2) / gain - temporal
    assert sp.simplify(temporal.diff(t).subs(t, 0) - 2 * sp.pi * m**2 / eta) == 0
    assert sp.simplify(spatial.diff(t).subs(t, 0) - 2 * sp.pi * m**2 / (3 * eta)) == 0
