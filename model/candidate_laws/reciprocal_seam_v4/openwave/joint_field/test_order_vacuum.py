"""Independent checks of the magnetic cut, measured price and one address."""

import json
from math import exp, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import expm

from . import order_vacuum as o


def test_changing_the_cut():
    # One mode at a time. Transpose for observables, inverse for preparations.
    for k in o.vacuum.modes()[4]:
        r = sqrt(k) / 3
        b = np.array([[1, r], [0, 1]])
        a = np.array([[1, 0], [-r, 1]])
        cov = np.array([[1, r / 2], [r / 2, 1]])
        q = np.array([[1, -r / 2], [-r / 2, 1]])
        np.testing.assert_allclose(b @ a @ cov @ (b @ a).T, cov, atol=1e-13)
        np.testing.assert_allclose((b @ a).T @ q @ b @ a, q, atol=1e-13)
        np.testing.assert_allclose(b.T @ q @ b, cov, atol=1e-13)
        np.testing.assert_allclose(b @ q @ b.T, cov, atol=1e-13)
        np.testing.assert_allclose((a @ b).T @ cov @ a @ b, cov, atol=1e-13)
        np.testing.assert_allclose((a @ b) @ q @ (a @ b).T, q, atol=1e-13)
        assert (b @ cov @ b.T)[0, 0] == pytest.approx(1 + 2 * r * r)


def test_incident_transfer():
    data = json.loads(o.OUT.read_bytes())
    fresh = json.loads(json.dumps(o.report()))
    for name, row in data.items():
        if name == "sharp_at_11":
            for a, b in zip(row, fresh[name], strict=True):
                assert a == pytest.approx(b, abs=1e-12, rel=0)
        elif name == "remote_minus_parked" or isinstance(row, float):
            assert row == pytest.approx(fresh[name], abs=1e-12, rel=0)
        else:
            assert row == fresh[name]
    chart, sites, c, areas, *_ = o.vacuum.modes()
    k = o.first.bank(chart)
    cov = o.first.gaussian(k)
    s = sites[0]
    var = cov[s, s]
    var2 = (cov + 2 * k @ cov)[s, s]
    assert var2 == pytest.approx(data["unmatched_variance"])
    z = np.zeros(chart.faces)
    for key, u in data["unit_flux_tilt"].items():
        z[int(key)] = u
    kick = c @ (z / areas) / 3
    assert kick[s] == pytest.approx(1)
    assert max(map(abs, chart.divergence(kick).values())) < 1e-13

    def pr(mu, v):
        def integrand(x):
            y = mu + sqrt(v) * x
            h = np.diag([y * y, (y + 3) ** 2]) / 108 + pi / 4 * np.array(
                [[1, -1], [-1, 1]]
            )
            return exp(-x * x / 2) * abs(expm(-1j * h)[1, 0]) ** 2 / sqrt(2 * pi)

        return quad(integrand, -11, 11, epsabs=1e-13, epsrel=1e-13)[0]

    for row in data["sharp_at_11"]:
        for name, mu, v in (
            ("forward", 0, var),
            ("reverse_matched", 0, var),
            ("reverse_covariance_only", row["kick"], var),
            ("reverse_unchanged", row["kick"], var2),
        ):
            assert row[name] == pytest.approx(pr(mu, v), abs=1e-12, rel=0)
        assert row["forward"] - row["reverse_unchanged"] > 0.00057
    prior = json.loads(o.OUT.with_name("first.json").read_bytes())
    saved = prior["records"][1]["readings"]["sharp"]
    assert data["remote_minus_parked"]["forward"] == pytest.approx(
        saved["signed_change"]
    )
    assert data["remote_minus_parked"]["reverse_raw"] == 0
