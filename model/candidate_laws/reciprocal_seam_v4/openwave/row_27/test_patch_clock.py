"""Independent swap algebra, clock and source controls for the three local readers."""

import json
from math import log, pi

import numpy as np

from . import patch_clock as m


def test_all_inputs():
    # Gaussian integer matrices, all double components small exact integers.
    ids = np.arange(27).reshape(3, 3, 3)
    eye = np.eye(27)
    A, B = [eye[ids.swapaxes(i, i + 1).ravel()] for i in (1, 0)]
    # Odd effects after two visits or waits. Denominators divide 2^j.
    v = eye
    cols = []
    for j in range(1, 9):
        link = B if j % 2 else A
        y = v.conj().T @ (eye - link) @ v
        cols.append((A @ y @ A - y) * 2 ** (8 - j))
        v = (eye + 1j * link) @ v
    dx = np.diff(cols, axis=0)
    assert np.any(2 * cols[1] + 3 * cols[0])  # arbitrary inputs may have a DC shift
    assert not np.any(2 * (dx[2:] + dx[:-2]) + 3 * dx[1:-1])
    for arm in (cols[::2], cols[1::2]):
        x, y, z = np.diff(arm, axis=0)
        assert not np.any(4 * (x + z) - y)
    # Symmetric and alternating sector projectors, scaled by six.
    S = eye + A + B + A @ B @ A + A @ B + B @ A
    Alt = eye - A - B - A @ B @ A + A @ B + B @ A
    M = 6 * eye - S - Alt
    h = 5 * M - 8 * S  # 240 times (-2 S/60 + M/48)
    for t in A, B:
        assert not np.any(t @ h - h @ t)
        assert np.trace(h @ (eye - t)) == 480
    assert np.trace(h) == 0


def test_clock_and_held():
    r = m.run()
    m.d.check(r, json.loads(m.OUT.read_text()))
    u = r["trials"]
    goals = []
    for name, row in u.items():
        x, y = m.contrasts(row["readings"]).T
        np.testing.assert_allclose(x, y, atol=2e-14, rtol=0)
        p = 3 - 4 * row["repeat"]
        r = m.c.R
        L, H = p + x[0] * (1 + 1 / r) / 3, p + x[0] * (1 - 1 / r) / 3
        goals.append([p, x[0], log(L / H) / (pi * r)])
        if name == "equal_channels":
            assert max(abs(x)) < 1e-13
        if "cosines_0_16_12" in row:
            np.testing.assert_allclose(
                m.fits(row["readings"]), [1 / 8, -3 / 4, 1 / 8], atol=2e-13, rtol=0
            )
            for i, z in enumerate([x[::2], y, x[1::2]]):
                dc = np.diff(z)
                assert abs(dc[1]) > (0.154 if i == 1 else 0.100)
                assert (1 + (0.75 if i == 1 else 0.125)) * 0.00016 / (
                    abs(dc[1]) - 0.00016
                ) < 0.0019
        # The pure sine is specific to these stationary trials.
        np.testing.assert_allclose(x[1], -1.5 * x[0], atol=2e-14, rtol=0)
        np.testing.assert_allclose(
            2 * x[2:] + 3 * x[1:-1] + 2 * x[:-2], 0, atol=2e-14, rtol=0
        )
    (p, d, g), (q, e, h), (z, b, k), _ = goals
    assert abs(q - p - 0.04) < 1e-13 and abs(z - p) < 1e-13
    assert abs(e - d) < 1e-13 and d > 0.056 and b < -0.00029
    assert abs(g - 2 * m.c.prepare()[0] / pi) < 1e-12 and 0.299 < h < 0.300 and k < 0
    ref = m.contrasts(u["reference"]["readings"])
    stall = m.contrasts(json.loads(m.OUT.read_text())["wait_instead_of_BA"])
    np.testing.assert_allclose(stall, ref[:6], atol=2e-14, rtol=0)
    assert np.min(abs(stall[2:4] - ref[4:6])) > 0.100
