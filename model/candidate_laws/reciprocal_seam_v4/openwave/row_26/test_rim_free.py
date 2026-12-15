"""Independent spherical-slice quadrature and checks on frozen coefficients."""

import json
from math import pi, sqrt

import numpy as np

from . import rim_free as c


def integrals(star, v, sigma):
    # Integrate U on the static slice without using the analytic angular mean.
    z, w = np.polynomial.legendre.leggauss(20)
    gamma = 1 / sqrt(1 - v * v)
    a = c.A

    def rim(r):
        gain = star / (sqrt(1 - r * r) - gamma * v * r * z)
        difference = (r * gain) ** 2 * ((gamma * z) ** 2 - (1 - z * z) / 2)
        return 2 * pi * r * r * (w @ (gain**3 * (1 + sigma * difference)))

    V = (
        a
        / 2
        * sum(
            weight * rim(r) / sqrt(1 - r * r)
            for r, weight in zip((z + 1) * a / 2, w, strict=True)
        )
    )
    # Integrate canonical energy plus displacement on the flat boosted ball.
    radius = a * star / sqrt(1 - (gamma * a) ** 2)
    speed = v / c.Q
    g = 1 / sqrt(1 - speed**2)
    t = star * c.Q / (1 - (gamma * a) ** 2)
    r = radius * (z[:, None] + 1) / 2
    x = speed * (gamma * a) ** 2 * t + g * r * z
    m = t + g * speed * r * z
    p = 1 + sigma * (x**2 - r**2 * (1 - z * z) / 2)
    canonical = 2 * sigma * speed * g * g * x
    Y = pi**2 * np.sum(w[:, None] * w * r**2 * ((radius**2 - r**2) * canonical + m * p))
    return rim(a), V, Y


def test_independent_geometry_and_replay():
    data = json.loads(c.OUT.read_bytes())
    fresh = c.report()
    for key in (
        "manifest_sha256",
        "calibration_sha256",
        "group",
        "radius",
        "calibrated_centre",
    ):
        assert fresh[key] == data[key]
    for name, (_, v, sign) in c.PANELS.items():
        row = data["panels"][name]
        for key, val in row.items():
            np.testing.assert_allclose(
                fresh["panels"][name][key], val, atol=1e-13, rtol=0
            )
        assert row["aperture_margin"] > 0.061
        B, V, Y = integrals(data["calibrated_centre"], v, sign)
        np.testing.assert_allclose(
            [row["B"], row["V"], row["Y"]], [B, V, Y], atol=2e-14, rtol=0
        )
    assert (data["panels"]["X"]["Y"] - data["panels"]["Y"]["Y"]) / 2 > 1.79e-5


def test_unseen_outputs_and_resolution():
    data = json.loads(c.OUT.read_bytes())
    for count, d in data["combinations"].items():
        new = c.report()["combinations"][count]
        assert new["names"] == d["names"]
        for key in d.keys() - {"names"}:
            np.testing.assert_allclose(new[key], d[key], atol=2e-10, rtol=1e-8)
        rows = [data["panels"][key] for key in d["names"]]
        w = np.array(d["weights"])
        assert abs(w[0] - w[1] - 1) < 1e-12 and sum(abs(w)) < 1.2
        if count == "4":
            assert abs(sum(w)) < 1e-12
        for field in ("B", "V", "H"):
            assert abs(w @ [row[field] for row in rows]) < 2e-15
        assert -8.528e-6 < d["T"] < -8.527e-6
        for shift in (-1, 0, 1):
            energy = [row["T"] + 2 * pi * shift * row["H"] for row in rows]
            corrected = [row["Y"] - 2 * pi * (shift + 1 / 6) * row["B"] for row in rows]
            np.testing.assert_allclose(
                [w @ energy, w @ corrected], d["T"], atol=1e-15, rtol=0
            )
        u = 1e-8
        residual = sum(abs(w)) * (u + 24e-9) + 1e-9 * sum(abs(row["H"]) for row in rows)
        assert 2 * pi * residual < 2.57e-7
