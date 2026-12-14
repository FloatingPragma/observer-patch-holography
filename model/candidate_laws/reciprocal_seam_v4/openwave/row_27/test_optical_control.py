"""Independent differential drive on the full Laplacian, all four arms."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.sparse import csr_matrix

from . import optical_control as m

REC = json.loads(m.OUT.read_bytes())


def test_replay():
    assert m.run() == REC
    assert REC["second_Y3_Y4_over_X3"] == {
        "232": ["1", None],
        "255": ["0", "1/9"],
        "256": ["0", "-1/9"],
    }
    delta = F(2, 10**7)
    assert 2 * delta * (1 + F(1, 162) + F(1, 9)) < F(1, 2187)
    assert F(1, 243) - 2 * delta > 2 * delta


def test_four_arms():
    c, *_ = m.rim.fr.sphere_input.build(False)
    C = csr_matrix(
        np.array([[d.get(k, 0) for d in c.curl] for k in range(len(c.seams))])
    )
    L = C.T @ C
    assert {i for i, _ in c.sides[888]} == {236, 232}
    side = C[888]
    for key, j, gain, wait in (
        ("near", 257, 1 / 81, 2),
        ("far", 255, 1, 0),
        ("other", 256, 1, 0),
        ("cut", 255, 1, 0),
    ):
        op = L - side.T @ side if key == "cut" else L
        for y in (-1, 1):
            p = np.zeros((len(c.areas), 4))
            p[[236, 232, 252, 256]] = np.array([1, -1, y, -y])[:, None]
            q = np.zeros_like(p)
            q[251] = [0.1, -0.1, 0.1, -0.1]
            taps, readings = [], []
            for n in range(4):
                p -= op @ q / 3
                q += p / (3 * np.array(c.areas, dtype=float)[:, None])
                taps.append(p[j, :2].copy())
                if n >= wait:
                    q[j, :2] += gain * taps[n - wait]
                readings.append(
                    np.stack([p[251], q[257] - q[251], q[236] - q[251]])
                    @ np.array([5, -5, -5, 5])
                )
            got = [readings[1][0], *readings[2], readings[3][0], readings[3][2]]
            expected = [float(F(x)) for x in REC["readings"][key]]
            np.testing.assert_allclose(got, expected, atol=1e-13, rtol=0)
