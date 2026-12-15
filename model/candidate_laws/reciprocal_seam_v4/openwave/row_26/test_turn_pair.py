"""Verify synthetic projections directly on the two-port Hamiltonians."""

from math import sin, pi, hypot, cos, acos
import json
import numpy as np
from ...runner import check
from . import turn_pair as t


def test_receipt():
    saved = json.loads(t.OUT.read_bytes())
    check(t.report(), saved)
    assert saved["measured_angles"] is None


def test_gradient_and_control():
    def params(g, y):
        w = hypot(g, y)
        return 1 - 2 * (y * sin(w) / w) ** 2, (g * sin(w) / w) ** 2

    for f in (-1, 0):
        g = pi / 4
        y = (6 * f + 9) / 216
        c, p = params(g, y)
        b = t.price.calibrated(c, p)
        for h in (3, 15):
            row = t.tune(c, p, b, h)

            def measure(dg, dy):
                eps = 1e-6
                u, v = params(g + eps * dg, y + eps * dy)
                w, z = params(g - eps * dg, y - eps * dy)
                dc = (u - w) / (2 * eps)
                dp = (v - z) / (2 * eps)
                rr = []
                for k in row["pitches"]:
                    a = acos(c - p * (1 - cos(k)))
                    rr.append(
                        -0.93
                        + (0.14 * a * sin(a) - 0.39 * (dc - (1 - cos(k)) * dp))
                        / (k * p * sin(k))
                    )
                return np.dot(rr, row["weights"]) - (-0.93 + 0.14 * h)

            assert abs(measure(0, 1)) < 1e-8
            assert abs(measure(1, 0)) > 0.05
            assert sum(map(abs, row["weights"])) < 3
