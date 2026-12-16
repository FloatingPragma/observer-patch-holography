"""Check the signed sum against the exact midpoint cancellation and a rotated test."""

import json

import numpy as np
from . import cone_return as c


def test_contact_transfer():
    data = c.result()
    assert data["marked"] == []
    assert data["J"] == data["N"] == 12 and data["lags"] == 26
    for m in c.RADII:
        d = c.J // m
        r = data["axial"][str(m)]
        pulses = r["pulses"]
        expected = [
            (sign * m + (2 * i + 1 - d) / d, -sign / c.J)
            for sign in (-1, 1)
            for i in range(d)
        ]
        np.testing.assert_allclose(pulses, expected, atol=1e-10, rtol=0)
        assert abs(r["future"]["weight"] - 1 / m) < 1e-12
        assert abs(r["future"]["centre"] - m) < 1e-10
        assert abs(r["cubic"] - m**2 - (1 - 1 / d**2)) < 1e-9
    full = data["axial"]["12"]
    assert abs(dict(full["local_only"])[10] + 1 / 12) < 1e-12
    assert 10 not in dict(full["pulses"])
    # Duplicate the last two antipodal samples, retaining the same offsets.
    u = c.projections(12)
    w = c.s.ordered(c.s.apparatus(26))
    imbalance = dict(c.bins(np.r_[u, u[0], u[-1]], w))
    assert abs(imbalance[10] - 1 / 14) < 1e-12
    assert abs(imbalance[12] + 1 / 7) < 1e-12


def test_single_sky():
    rays = c.axes()
    np.testing.assert_allclose(rays.T @ rays / 24, np.eye(3) / 3, atol=1e-13, rtol=0)
    np.testing.assert_allclose(np.linalg.norm(rays, axis=1), 1, atol=1e-13, rtol=0)
    d = c.result()
    for r in d["triad"]:
        z = r["future"]
        assert abs(z["weight"] - 0.5) < 1e-12 and abs(z["centre"] - 2) < 1e-10
        assert abs(z["variance"] - 1 / 3) < 1e-10
        assert abs(r["cubic"] - 5) < 1e-9
        assert min(abs(k) for k, v in r["pulses"]) > 1
    assert abs(d["bisector_cubic"] - 5) < 1e-9
    assert abs(dict(d["bisector"])[0.5] + 1 / 6) < 1e-12


def test_saved():
    def check(a, b):
        if isinstance(a, dict):
            assert a.keys() == b.keys()
            for k in a:
                check(a[k], b[k])
        elif isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                check(x, y)
        else:
            assert abs(a - b) < 1e-12

    check(c.result(), json.loads(c.OUT.read_text()))
