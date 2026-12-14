"""Direct comparison at every saved threshold and the bearing-free obstruction."""

from fractions import Fraction as F
import json
from math import asin, cos, log, pi, sqrt

import numpy as np
from scipy.optimize import brentq

from . import shell_order as m


def test_bound():
    out = m.run()
    assert out == json.loads(m.OUT.read_text())
    assert out["events"] == 86526
    top = F(out["upper"]["mass_length_upper"])
    low = F(out["permitted_shell"]["mass_length_lower"])
    assert F(".000079639") < low < top < F(".000079906")
    assert 1000 * low > 996 * top
    assert F(".000195") > F(out["upper"]["compactness_upper"])
    # Independent sum over all three pairs: sum |v_i-v_j|² ≤ 3 sum |v_i|².
    # Radial errors are absorbed by a_i=2δ_i−δ_i² and monotonicity.
    e = m.LIMIT
    assert 3 * m.RATIO**2 * (1 - e) > 2 * e
    assert 9 * m.RATIO**2 * (2 * e - e * e) < 3
    assert F(out["permitted_shell"]["minimum_order_slack"]) > F(".000048")


def test_four_clock_control_would_be_rejected():
    # The earlier shell fit all its restricted comparisons.
    _, p, _ = m.c.records()
    top = m.ceiling(p)
    assert (
        F(top["compactness_upper"])
        < F(".000195")
        < m.c.bound(3728)["compactness_upper"]
    )


def test_full_affine_ranges():
    # Independently solve for the physical shell, use exact Euclidean angles
    # and a lower comparison cone, then enumerate every relevant clock edge.
    _, p, _ = m.c.records()
    D = p["direct_records"]
    counts = p["productive_ticks"]
    d, w, rho = map(float, (m.D_C, m.D_N, m.RHO))
    phi = asin(float(m.ARM) / w)
    radii = [d, w, w, w, 0, rho, rho]
    for h in [0.0, float(m.H)]:

        def locate(u):
            def excess(x):
                return rho * sqrt(1 - h) * (x - 1 + h * log((x - h) / (1 - h))) - (
                    u - rho
                )

            return brentq(excess, 1, 4000)

        c, b = locate(d), locate(w)
        z = sqrt((1 - h / c) / (1 - h))
        a = sqrt((1 - h / c) / (1 - h / b))
        assert 1 <= z <= float(m.Z)
        assert 1 <= a <= 1 + 1e-10
        rate = [1.0, a, a, a, z, z, z]
        offsets = [0.0, 0.0, 0.0, 0.0] + [-5119 * (z - 1)] * 3
        points = [(0.0, 0.0, 1.0)] + [
            (np.sin(phi) * np.cos(t), np.sin(phi) * np.sin(t), np.cos(phi))
            for t in (0, 2 * pi / 3, 4 * pi / 3)
        ]
        points += [(0.0, 0.0, 1.0), (0.0, 0.0, 1.0), (0.0, 0.0, -1.0)]
        for i in range(7):
            for j in range(7):
                if i == j:
                    continue
                theta = np.arccos(np.clip(np.dot(points[i], points[j]), -1, 1))

                def chord(angle):
                    return sqrt(
                        (radii[i] - radii[j]) ** 2
                        + 2 * radii[i] * radii[j] * (1 - cos(angle))
                    )

                lo, hi = chord((1 - 1.5 * h) * theta), chord(theta)
                for lag in [D[i][j] - 1, D[i][j]]:
                    start = np.arange(min(counts[i], counts[j] - lag) + 1)
                    delta = (
                        rate[j] * (start + lag)
                        + offsets[j]
                        - rate[i] * start
                        - offsets[i]
                    )
                    if lag == D[i][j]:
                        assert np.min(delta) > hi + 4.8e-5
                    else:
                        assert np.max(delta) < lo - 4.8e-5
