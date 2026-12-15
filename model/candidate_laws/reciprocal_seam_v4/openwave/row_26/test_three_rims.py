"""Check forecasts, anchor counterexample and one-way support."""

import json
from math import atanh, sqrt
import numpy as np
from . import three_rims as r


def test_received():
    doc = json.loads(r.OUT.read_bytes())
    new = r.report()
    assert (
        doc["measured_eta"]
        is doc["observed_means"]
        is doc["measured_local_bounds"]
        is None
    )
    for v, z in new["control_derivatives"].items():
        np.testing.assert_allclose(doc["control_derivatives"][v], z, atol=1e-8, rtol=0)
    for a, b in zip(doc["predictions"], new["predictions"], strict=True):
        for k in a:
            np.testing.assert_allclose(a[k], b[k], atol=1e-10)
    for k in doc["held"]:
        for x in ("blank", "slopes"):
            np.testing.assert_allclose(doc["held"][k][x], new["held"][k][x], atol=1e-8)
    np.testing.assert_allclose(
        doc["missed_rim_correction"], new["missed_rim_correction"], atol=1e-8
    )


def test_targets():
    for p in (0.5, 1 / 3):
        a = r.slope("target", p)
        np.testing.assert_allclose(a[:4], [1, 1, 8 / 5, 64 / 55], atol=1e-8, rtol=0)
        b = r.U * p / r.q(r.U)

        def primitive(x):
            return atanh(sqrt((1 + b * b) * x * x - b * b))

        blank = r.read(0, launch=p)
        assert abs(blank[5] - primitive(r.V) + primitive(r.U)) < 1e-13
        assert -0.190 + blank[5] < 0.13


def test_missing_signs():
    ctl = r.slope("conformal")
    # Independent boundary term from restoration of the areal radius.
    w = r.W
    z = (w - r.U) * (r.V - w)
    assert abs(ctl[-1] - z) < 1e-9
    assert abs((1 - ctl[0]) * (r.gain(w) - r.gain(r.U)) - z / (w * r.q(w))) < 1e-8
    assert ctl[0] < 1 < ctl[1]
    np.testing.assert_allclose(
        r.slope("conformal", moving=False)[:3], [1, 1, 8 / 5], rtol=0, atol=1e-8
    )
    clock = r.slope("clock")
    np.testing.assert_allclose(clock[:3], [1, 1, 8 / 5], rtol=0, atol=1e-8)
    # Lapse perturbation (r-u)(v-r) changes the held middle redshift.
    assert abs(clock[3] - 64 / 55 - z) < 1e-8
    assert abs(clock[4] - ctl[4]) > 1e-4
