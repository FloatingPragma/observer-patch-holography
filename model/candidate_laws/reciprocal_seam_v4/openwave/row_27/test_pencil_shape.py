"""Enclose the finite landing comparison, including independent bearing errors."""

import json
from math import asin, log, sqrt

from flint import acb, arb, ctx
import numpy as np
import pytest

from . import pencil_shape as ps


def ray(mu, den):
    def f(x):
        return x**2 - 1 - 2 * mu * x**3

    # Outward ray with positive analytic square root.
    start = den**2 * f(arb(4))
    phase = acb.integral(
        lambda x, analytic: 1 / (start - f(x)).sqrt(analytic=analytic), 2, 4
    )
    assert phase.imag.contains(0)
    return phase.real


def contrast(mu, err):
    k = ((3 - 16 * mu) / (15 - 128 * mu)).sqrt()
    # The same k is inferred only from the second bearing.
    a = ray(mu, 3) + err
    b = ray(mu, 2) + err
    k = 2 * ((k / 2).asin() + err).sin()
    d = 0
    for phi, den, sign in ((a, 3, -1), (b, 2, 1)):
        x = ((den**2 - 1) / (den**2 - k * k)).sqrt()
        d += sign * ((phi / 2).tan().log() + x.atanh())
    return d


def test_finite_measurement():
    data = json.loads(ps.OUT.read_bytes())
    assert data["measured_contrast"] is None
    assert data["source_sha256"] == ps.report()["source_sha256"]
    np.testing.assert_allclose(data["slopes_per_mass"], ps.slopes(), rtol=1e-12, atol=0)
    for mu, name in (
        (0, "blank"),
        (0.0001, "mass_1e_4"),
        (-0.0001, "negative_control"),
    ):
        x = data[name]
        values = ps.shots(mu)
        np.testing.assert_allclose(
            values, [x["phi1"], x["phi2"], x["beta2"]], rtol=1e-12, atol=1e-14
        )
        assert abs(ps.reading(*values) - x["contrast"]) < 1e-12
    with ctx.workprec(128):
        m = arb(1) / 10000
        a = contrast(m, arb(0))
        assert arb("7.04730e-6") < a < arb("7.04732e-6")
        assert contrast(-m, arb(0)) < 0
        assert abs(contrast(arb(0), arb(0))) < arb("1e-26")
        e = arb(0, "1e-7")
        # Independent +/- errors on three readings in each arm.
        blank = contrast(arb(0), e)
        assert contrast(m, e) - blank > blank - blank


def test_conformal_null_and_small_mass():
    for x, y in ((4, 2), (4.4, 1.9), (6, 4), (5, 1.1)):
        assert abs(ps.reading(*ps.shots(0, x, y))) < 1e-13
    step = 1e-6
    measured = (ps.reading(*ps.shots(step)) - ps.reading(*ps.shots(-step))) / (2 * step)
    assert abs(measured - ps.slopes()[-1]) < 2e-9

    # Independently time the repeat in the stationary metric.
    def ratio(mu):
        return sqrt((1 - 1 / 4 - 4 * mu) / (1 - 1 / 16 - 8 * mu))

    clock = (log(ratio(step)) - log(ratio(-step))) / (2 * step)
    assert abs(clock - 1.6) < 1e-9
    assert abs(measured / clock - ps.report()["contrast_per_log_spacing"]) < 2e-9
    with pytest.raises(ValueError):
        ps.reading(0.4, 0.2, asin(0.2))
