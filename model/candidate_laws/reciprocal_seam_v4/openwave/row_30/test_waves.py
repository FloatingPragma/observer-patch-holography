"""Rebuild the five-cell predictions and check all wavelengths between the stops."""

import json
from math import cos, pi, sin, sqrt
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import waves as m

DOC = json.loads(Path(m.__file__).with_name("waves.json").read_bytes())


def test_receipt_and_controls():
    check(m.read(), DOC)
    assert DOC["absolute_rest_energy"] is None
    for d in DOC["charged"]:
        for name, (x, y) in d["controls"].items():
            np.testing.assert_allclose(x["returns"], y["returns"], atol=1e-13, rtol=0)
            if name == "parked":
                assert y["fringes"][1] - x["fringes"][1] > 0.019
            else:
                np.testing.assert_allclose(y["fringes"], [0.2, 0.2], atol=1e-13)
        assert (
            abs(d["records"][5]["returns"][1][0] - d["records"][0]["returns"][1][0])
            > 1e-4
        )


def test_interior_independent_transfer():
    eye = np.eye(2, dtype=complex)
    for d in DOC["charged"] + [DOC["neutral"]]:
        g = pi / 4
        delta = 0 if d["f"] is None else (6 * d["f"] + 9) / 108
        w = sqrt(g * g + delta * delta / 4)
        b = cos(w) + 0.5j * delta * sin(w) / w
        t = 1j * g * sin(w) / w
        assert abs(abs(t) ** 2 - d["transfer"]) < 1e-13
        for r in d["records"]:
            k = r["pitch"]
            assert r["k"][0] < k < r["k"][1]
            z = -np.exp(1j * k)
            u = np.array([[b, t / z], [t * z, b.conjugate()]]) @ np.array(
                [[b, t], [t, b.conjugate()]]
            )
            np.testing.assert_allclose(u @ u.conj().T, eye, atol=1e-14)
            for n, tag in [(1, "one"), (2, "two")]:
                power = np.linalg.matrix_power(u, n)
                raw = [
                    abs(np.vdot(ray, power @ ray)) ** 2 / 5 for ray in m.short.PROBES
                ]
                np.testing.assert_allclose(raw, r["returns"][n - 1], atol=2e-14, rtol=0)
                theta = abs(np.angle(np.linalg.eigvals(u)[0]))
                assert r[tag][0] < theta < r[tag][1]
            np.testing.assert_allclose(
                r["fringes"], [(1 + cos(k)) / 5, (1 + sin(k)) / 5], atol=2e-14
            )
            # Four-count prediction from the first three probabilities alone.
            s = 5 * sum(r["returns"][0]) - 2
            assert abs(5 * sum(r["returns"][1]) - 1 - 2 * s * s) < 1e-13
            for v in (-1, 1):
                for w0 in (-1, 1):
                    m.decode(
                        dict(
                            r,
                            fringes=np.array(r["fringes"]) + m.EPS * np.array([v, w0]),
                        )
                    )


def test_entire_band():
    iv = MPIntervalContext()
    iv.dps = 36
    g = iv.pi / 4
    for f in (-1, 0):
        delta = iv.mpf(6 * f + 9) / 108
        w = iv.sqrt(g * g + delta * delta / 4)
        p = (g * iv.sin(w) / w) ** 2
        mu2 = p * (delta / g) ** 2

        def square(y):
            s = iv.sqrt(mu2 / 4 + p * iv.sin(iv.sqrt(y) / 2) ** 2)
            return (2 * iv.atan2(s, iv.sqrt(1 - s * s))) ** 2

        start, end = square(0), square(iv.mpf(1) / 100)
        assert p < 0.5 and end < iv.mpf(".11") ** 2
        slope = p * iv.sqrt(start) / iv.sin(iv.sqrt(start))
        assert iv.mpf(".500018") < slope < iv.mpf(".500168")
        assert end / (start + iv.mpf(".005")) > iv.mpf(".99965")
        assert square(iv.mpf(".16")) / (start + iv.mpf(".08")) < iv.mpf(".995")
        q = 1 - iv.mpf(".11") ** 2 / 6
        assert 1 / (2 * q) * 1 / (6 * q) < q / 6
