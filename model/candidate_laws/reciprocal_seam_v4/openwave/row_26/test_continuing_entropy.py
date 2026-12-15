"""Check the areas proposed for consecutive messages on the same release."""

import json
from fractions import Fraction as F
from math import isclose, log, sqrt

import numpy as np
import sympy as s
from . import continuing_entropy as c


def test_all_bands():
    assert json.loads(c.OUT.read_text()) == json.loads(
        json.dumps(c.report(), default=str)
    )
    for a in [F(-1, 8), F(0), F(1, 4), F(1, 2), F(1)]:
        data = c.follow(a, 48)
        assert data[1]["match_slope_per_s"] == a / 8
        assert all(float(i["residual_in_log_two"]) > (8 - sqrt(35)) / 24 for i in data)
        assert abs(data[-1]["residual_in_log_two"] - (1 - 2 / (4 - a))) < F(1, 10000)
    assert c.follow(F(1), 3)[2]["match_slope_per_s"] == -F(1, 32)


def test_telescope_and_norm():
    # Actual local three-colour matrix units in G,H,I order.
    def exchange(i, j):
        t = np.eye(27, dtype=int).reshape((3,) * 6).swapaxes(i, j)
        return s.Matrix(t.reshape((27, 27)).tolist())

    ident = s.eye(27)
    S, T, W = exchange(0, 1), exchange(0, 2), exchange(1, 2)

    def centred(swap):
        return ident / 6 - swap / 2

    x, y, h = map(centred, (S, T, W))
    u = (ident + s.I * T) * (ident + s.I * S) / (1 + s.I) ** 2
    assert (u.H * (x + y / 2) * u - x / 2 - y).expand() == s.zeros(27)
    assert ((u.H * y * u) * h).trace().expand() == 3
    assert (x * y).trace() == 0 and (x * x).trace() == (y * y).trace() == 6
    # After the first period, before the local output channel.
    q = (u * x * u.H / 2).expand()
    assert (x * q).trace().expand() == s.Rational(3, 2)
    # Erasing G projects the perturbation onto its HI part.
    r = s.kronecker_product(
        s.eye(3) / 3, sum((q[i : i + 9, i : i + 9] for i in (0, 9, 18)), s.zeros(9))
    )
    assert r.expand() == h / 4
    m = (q + r) / 2
    assert ((m * m).trace() / 6).expand() == s.Rational(7, 64)
    assert (8 - sqrt(35)) / 24 > 0


def test_actual_trit_entropy():
    def binary(p):
        return -p * log(p) - (1 - p) * log(1 - p)

    def score(s, slopes):
        ans = binary(s)
        for b in slopes:
            f = 0.5 + float(b) * (s - 1 / 3)
            ans += binary(f) + (1 - f) * log(2)
        return ans

    def slope(b):
        h = 1e-6
        return (score(1 / 3 + h, b) - score(1 / 3 - h, b)) / (2 * h)

    assert abs(slope([0.5, 0.5])) < 1e-8
    for a in (F(-1, 8), F(0), F(1, 4), F(1)):
        seq = c.follow(a, 5)
        assert isclose(
            slope([t["match_slope_per_s"] for t in seq]),
            float(seq[-1]["residual_in_log_two"]) * log(2),
            abs_tol=2e-9,
        )
