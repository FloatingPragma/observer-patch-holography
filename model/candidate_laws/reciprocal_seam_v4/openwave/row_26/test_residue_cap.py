"""Check the residue prediction against the tilted stress and a radial control."""

import json
from math import pi, sinh

import numpy as np
import pytest
from scipy.integrate import quad

from . import residue_cap as rc


def test_tilted_caps():
    t = rc.tilted
    c = json.loads(t.h.OUT.read_bytes())
    saved = json.loads(rc.OUT.read_bytes())
    assert saved["manifest"] == c["manifest_sha256"]
    rates = rc.detector(8)
    for radius, speed in [
        (1 / 16, 0.6),
        (1 / 8, 0),
        (1 / 8, 0.6),
        (1 / 8, -0.6),
        (1 / 6, 0.6),
    ]:
        cap = t.cap(c, radius, speed)
        expected = t.slopes(cap)
        bulk, rim = expected["half_bulk"], expected["half_rim"]
        z = rc.profile(cap)
        a = z[0] + (z[2] + z[3]) / 3
        b = z[1] + (z[3] - 2 * z[2]) / 3
        np.testing.assert_allclose(
            [4 * pi**2 * b / 15, 4 * pi**2 * a / 3], [bulk, rim], rtol=1e-12, atol=1e-15
        )
        y = rates @ z
        res = rc.decode(y)
        assert abs(res["bulk"] - bulk) < 2e-5 * abs(bulk) + 1e-15
        assert abs(res["rim"] - rim) < 1e-5 * abs(rim) + 1e-15
        if radius == 1 / 8 and speed == 0.6:
            assert y.min() > 5.79e-6 and res["bulk"] < -8.52e-6
            for row in saved["half_difference"]:
                check = rc.detector(row["level"]) @ z
                np.testing.assert_allclose(check, row["residues"], atol=1e-14, rtol=0)
                for key, value in rc.decode(check).items():
                    assert abs(value - row[key]) < 1e-14
            assert abs(res["held_error"]) < 1.34e-10
    with pytest.raises(ValueError):
        rc.profile(t.cap(c, 0.4, 0.6))


def test_square_of_quadratic_wave():
    def rate(x, m):
        return (
            8
            * pi**3
            * x
            * x
            * (1 - 2 * x * x) ** 2
            / 9
            * (1 / sinh(pi * x) ** 2 - m * m / sinh(pi * m * x) ** 2)
        )

    y = np.array([quad(rate, 0, 14, args=(m,), epsabs=1e-12)[0] for m in (2, 4, 8)])
    saved = json.loads(rc.OUT.read_bytes())["quadratic_per_radius6"]
    np.testing.assert_allclose(y, saved["residues"], atol=1e-12, rtol=0)
    assert rc.decode(y)["held_error"] > 0.0355
    # Three widths suffice for a spectrum of degree four in x.
    design = 1 - np.array([2.0, 4.0, 8.0])[:, None] ** -np.array([1, 3, 5])
    rim, lower, higher = np.linalg.solve(design, y)
    np.testing.assert_allclose(
        [rim, lower + higher],
        [4 * pi * pi / 27, -32 * pi * pi / 945],
        atol=1e-12,
        rtol=0,
    )
