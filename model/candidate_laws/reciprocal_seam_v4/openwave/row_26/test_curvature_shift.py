"""Check the independent radial and boundary responses, including the zero control."""

import json
from math import asin, pi

import numpy as np

from . import curvature_shift as cs


def test_volume_and_edge():
    for x in np.linspace(0, 0.8, 17):
        # In proper polar distance χ, x=sin χ and U=m★² sec² χ.
        u, lap = cs.plateau(x)
        np.testing.assert_allclose(lap, 6 * u / (1 - x * x), rtol=2e-15)
    for a in (*cs.RADII, 0.125, 0.77):
        row = cs.cap(a, {})
        v = 4 * pi * cs.STAR**2 * (a / cs.q(a) - asin(a))
        np.testing.assert_allclose(row["V"], v, atol=1e-15, rtol=1e-14)
        np.testing.assert_allclose(
            row["H"] + row["B"], 3 * cs.q(a) * v / a, atol=2e-14, rtol=0
        )
        for t in row["trials"]:
            expected = -pi * t["six_lambda"] * cs.q(a) * v / a
            assert abs(t["total"] - expected) < 2e-14
        pos, zero, neg = row["trials"]
        assert pos["total"] > 0 > neg["total"] and abs(zero["total"]) < 2e-14
        assert pos["wald"] == zero["eta_dA"] == 0


def test_reference_and_replay():
    saved = json.loads(cs.OUT.read_bytes())
    source = json.loads(cs.INPUT.read_bytes())
    replay = cs.report()
    assert saved["input_sha256"] == replay["input_sha256"]
    for row, ref in zip(saved["caps"], replay["caps"], strict=True):
        for k in ("a", "R", "Y", "B", "V", "H"):
            assert abs(row[k] - ref[k]) < 1e-14
        for old, new in zip(row["trials"], ref["trials"], strict=True):
            for k in new:
                assert abs(old[k] - new[k]) < 1e-14
        control = source["caps"][str(row["a"])]
        assert abs(control["radius"] - row["R"]) < 1e-15
        assert abs(control["constant_control_rim"] - row["Y"]) < 1e-14
        finite = [row["finite_Y"][k] for k in ("4", "6", "8")]
        np.testing.assert_allclose(
            finite, [ref["finite_Y"][str(k)] for k in (4, 6, 8)], atol=1e-14, rtol=0
        )
        assert 0 < finite[0] < finite[1] < finite[2] < row["Y"]
        assert (row["Y"] - finite[-1]) / row["Y"] < 0.0075


def test_pressure_control_from_prepared_turns():
    """Calculate the two source hypotheses, including finite aperture errors.

    This checks preparation and stress algebra only. No separate work
    instrument or strain readout is simulated here.
    """
    from . import current_ball as scalar

    signs = np.array([1, 1, 1, 1, 1, -1])
    centre = cs.STAR
    step = 1 / 32
    offsets = np.arange(-2, 3)
    for n in (32, 64, 128):
        waves = np.array(
            [scalar.mesh(centre + j * step, np.zeros(3), n) for j in offsets]
        )
        # Contrast of two untagged preparations versus the isolated temporal wave.
        t = offsets * step
        u = (centre + t) ** 2 * (2 * waves[:, 0] ** 2 - (waves**2) @ signs)
        np.testing.assert_allclose(
            u, (centre + t) ** 2 * (2 * t**2 + 1 / (3 * n * n)), atol=2e-15
        )
        first = np.array([1, -8, 0, 8, -1]) @ u / (12 * step)
        second = np.array([-1, 16, -30, 16, -1]) @ u / (12 * step**2)
        rho = -3 * u[2] - 3 * centre * first
        pressure = 3 * u[2] - centre**2 * second + centre * first
        np.testing.assert_allclose(
            [rho / centre**4, pressure / centre**4],
            [-12 / n**2, -4 + 4 / n**2],
            atol=1e-10,
            rtol=0,
        )
        # The flat conformal stress of both protocols agrees at release.
        gradients = []
        for point in np.eye(4) * step:
            pair = [
                scalar.mesh(centre + k * point[0], k * point[1:], n) for k in (-1, 1)
            ]
            gradients.append((pair[1] - pair[0]) / (2 * step))
        g = np.array(gradients)
        np.testing.assert_allclose(
            (g * signs) @ g.T, np.diag([1, 1 / 3, 1 / 3, 1 / 3]), atol=2e-14
        )
        velocity2 = 2 * g[0, 0] ** 2
        np.testing.assert_allclose(
            [velocity2 / 2, velocity2 / 2 - velocity2 / 3], [1, 1 / 3]
        )
