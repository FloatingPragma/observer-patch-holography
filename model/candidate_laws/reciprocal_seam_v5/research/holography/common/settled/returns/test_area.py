"""Independent integration of a transverse perturbation and of the shell readings."""

import json
from fractions import Fraction
from math import sqrt

from scipy.integrate import quad

from . import area as a
from . import survey as s


def bump(t):
    return max(0.0, 1.0 - t * t) ** 6


def perturb(w, u, v, rho_star):
    h = float(a.WIDTH)
    y = w / h
    derivative = bump(y) - 12 * y * y * max(0.0, 1 - y * y) ** 5
    return (rho_star / (rho_star + w)) * derivative * bump(u / h) * bump(v / h)


def test_compensated_cap():
    h = float(a.WIDTH)
    data = a.tests()
    assert json.loads(json.dumps(data)) == json.loads(
        (s.HERE / "area.json").read_bytes()
    )
    goal = float(Fraction(data["alternatives"]["area_per_coefficient"]))
    for u in (-h / 2, 0.0, h / 3):
        for v in (0.0, h / 3):
            r = sqrt(9 - u * u)
            # Only the inside half enters the test ball.
            assert (
                abs(
                    quad(lambda w, v=v, u=u, r=r: (r + w) * perturb(w, u, v, r), -h, 0)[
                        0
                    ]
                )
                < 1e-14
            )

    def stripe(u):
        return quad(lambda v: 3 * perturb(0, u, v, sqrt(9 - u * u)), -h, h)[0]

    assert abs(quad(stripe, -h, h)[0] - goal) < 1e-14
    assert goal > 0


def test_shell():
    for c, row in a.tests()["conditional_targets"].items():

        def transfer(t, c=c):
            def w(k):
                return max(0.0, (t * t - (c - k) ** 2) / (2 * t))

            return (w(7) - w(5)) / t**2

        assert (
            abs(
                quad(transfer, 2, 3)[0]
                - float(Fraction(row["shell_D_change_times_4pi_d_over_b"]))
            )
            < 1e-14
        )
