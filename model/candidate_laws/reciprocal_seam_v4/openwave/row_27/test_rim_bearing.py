"""Check the aperture predictions with four explicit arms on the full chart."""

from fractions import Fraction as F
import json
from math import asin, cos, degrees, pi, sin, sqrt

import numpy as np
from scipy.sparse import csr_matrix

from . import rim_bearing as m
from ...runner import check

REC = json.loads(m.OUT.read_bytes())


def test_replay():
    check(m.run(), REC)
    assert REC["proper_radius"] is None


def test_first_returns():
    chart, _, _, _ = m.fr.sphere_input.build(False)
    c = csr_matrix(
        np.array([[d.get(k, 0) for d in chart.curl] for k in range(len(chart.seams))])
    )
    lap = c.T @ c
    area = np.array(chart.areas, dtype=float)
    for r in REC["unit"] + [REC["attenuated"]]:
        i, j = r["sender"], r["mirror"]
        args = REC["contacts"][str(i)]
        ports = [a[3] for a in args]
        q = np.zeros((len(area), 4))
        q[i] = [0.1, -0.1, 0.1, -0.1]
        p = np.zeros_like(q)
        gain = float(F(r["gain"]))
        flags = np.array([5, -5, -5, 5])
        for n in range(1, r["count"] + 1):
            p -= lap @ q / 3
            q += p / (3 * area[:, None])
            q[j, :2] += gain * p[j, :2]
            if n < r["count"]:
                expected = (
                    [float(F(x)) for x in r["first_spokes"]]
                    if n + 1 == r["count"]
                    else [0] * 6
                )
                np.testing.assert_allclose(
                    (q[ports] - q[i]) @ flags, expected, atol=1e-12, rtol=0
                )
            expected = float(F(r["first_flux"])) if n == r["count"] else 0
            assert abs(p[i] @ flags - expected) < 1e-12
    ctl = REC["attenuated"]
    other = REC["unit"][-1]
    assert ctl["count"] == 2 and other["count"] == 4
    for key in ("first_spokes", "first_flux"):
        assert ctl[key] == other[key]


def test_resolution_and_local_scale():
    err = 2e-7
    eps = asin(6 * err * 243)
    assert eps < 0.000292
    assert abs(eps - REC["direction_error_bound_radians"]) < 1e-10
    for r in REC["unit"]:
        v = np.array([float(F(x)) for x in r["first_spokes"]])
        dirs = np.exp(2j * pi * np.arange(6) / 6)
        for power in (1, 2):
            length = abs((v**power) @ dirs)
            perturb = 6 * err if power == 1 else 2 * sum(v) * err + 6 * err**2
            assert asin(perturb / length) < 0.000292
    assert REC["incidence_degrees"] == [60, 90]
    assert degrees(pi / 12 - 2 * eps) > 14.96
    assert 0.8654 < sin(pi / 3 - 2 * eps)
    assert sin(pi / 3 + 2 * eps) / cos(2 * eps) < 0.8667
    # Different scales can align the inferred angles if calibration is dropped.
    assert 1.5 * 40 == 60


def test_flat_control_with_unequal_radii():
    # Count bins on every pair in the four-station sector.
    point = {237: (0, 0), 251: (2, 0), 257: (1.5, sqrt(3) / 2), 255: (1, sqrt(3))}
    r = json.loads(m.fr.OUT.read_bytes())
    rows = [*r["held"], *[[237, i, n, p] for i, _, _, _, _, n, p in r["hub"]]]
    for i, j, n, _ in rows:
        if i in point and j in point:
            distance = np.linalg.norm(np.subtract(point[i], point[j]))
            assert n - 1 < 2 * 0.95 * distance < n
    angles = []
    for i, j in [(251, 257), (257, 251)]:
        a = -np.array(point[i])
        b = np.subtract(point[j], point[i])
        angles.append(
            np.degrees(np.arccos((a @ b) / (np.linalg.norm(a) * np.linalg.norm(b))))
        )
    np.testing.assert_allclose(angles, REC["incidence_degrees"], atol=1e-10, rtol=0)
    assert abs(sqrt(3) / 2 - REC["conditional_optical_ratio_257_to_251"]) < 1e-12
