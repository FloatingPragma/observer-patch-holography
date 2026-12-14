"""Direct checks on the receiver, the entropies and control selection."""

from fractions import Fraction as F
import json

import numpy as np
from scipy.linalg import helmert

from . import crossing_action, two_ceilings as t
from .test_cap_mix import entropy


def test_replay():
    assert t.read() == json.loads(t.OUT.read_bytes())


def test_square_at_receiver():
    _, g, *_ = t.m.f.cm.chart_data()
    curl = g["curl"]
    p = curl[t.m.f.SEAMS].T
    q = np.zeros_like(p)
    work = (p.T / g["area"]) @ p / 2
    np.testing.assert_allclose(work, np.eye(2), atol=1e-13)
    for _ in range(2):
        q, p = crossing_action.step(curl.T @ curl, 1 / (3 * g["area"]), q, p)
    np.testing.assert_allclose(p[7], [1 / 9, 1 / 9], atol=1e-13)
    for i in range(-1000, 1001):
        r = F(2 * (1000 + i), 81 * 10**6)
        for sign in (-1, 1):
            n = t.select(r + sign * F(4, 10**8))
            if n == 8:
                assert i <= -3
            else:
                assert i >= -7


def test_direct_entropy_and_wrong_cap_control():
    d = json.loads(t.OUT.read_bytes())
    _, g, *_ = t.m.f.cm.chart_data()
    for row in d["controls"]:
        ids = row["faces"]
        n = len(ids)
        cap = t.m.f.cm.cap(g, ids)
        z = np.zeros((2 * n - 1, 2))
        z[n - 1 : -1] = helmert(n) @ g["curl"][t.m.f.SEAMS][:, ids].T
        v = cap @ cap.T / 2

        def at(c):
            return entropy(v + z @ np.array([[0.001, c], [c, 0.001]]) @ z.T)

        target = row["covariance_millionths"] * 1e-6
        h = 1e-7
        slope = (at(target + h) - at(target - h)) / (2 * h)
        assert abs(slope - row["slope"]) < 2e-6
        # At zero correlation, sending the opposite comparison lowers entropy.
        assert at(-target) < at(0) < at(target)
        for q in np.linspace(-0.001, 0.001, 21):
            assert at(q) - at(target) <= slope * (q - target) + 1e-9
            if (q + 5e-6) * target <= 0:
                assert at(target) - at(q) > row["guaranteed_nats"]
