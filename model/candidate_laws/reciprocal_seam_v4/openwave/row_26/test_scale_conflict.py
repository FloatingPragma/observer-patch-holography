"""Check incompatible rectangular errors and integrate independent optical controls."""

from fractions import Fraction as F
import json
from math import sqrt

from scipy.integrate import quad

from . import scale_conflict as c


def test_replay_and_feasibility():
    data = c.read()
    assert data == json.loads(c.OUT.read_bytes())
    assert data["observed_terminal"] is None
    (m, w), (p, q) = c.probes()
    eps = F(data["minimum_additional_error_nats"])
    assert F(".0001083") < eps < F(".0001084")

    # Largest ratio allowed by first versus smallest required by second.
    def gap(r):
        return (w + c.H + r) / (m - c.E - r) - (q - c.H - r) / (p + c.E + r)

    assert gap(eps) == 0 and gap(eps - F(1, 10**10)) < 0
    assert (w + c.H + eps) / (m - c.E - eps) == F(data["minimax_k"])
    # The two fourth-root intervals remain disjoint with deposit error.
    for (a, b), lo, hi in zip(
        c.probes(), ("1.55", "2.10"), ("1.58", "2.36"), strict=True
    ):
        assert F(lo) ** 4 < (b - c.H) / (a + c.E) < (b + c.H) / (a - c.E) < F(hi) ** 4


def test_one_angle_and_changed_spatial_ruler():
    # With constant lapse, U changes arclength but not the turn at r=b.
    # x is the inner areal radius with outer radius 1.
    def trial(x, u, inner):
        def vol(r):
            return quad(lambda t: t * t * u(t), 0, r)[0]

        q = (vol(1) / vol(x)) ** (1 / 3)
        for sine in (0.615, 0.625):
            assert (x > sine) == inner
            # Half-path from the turn to the rim, substituting r²=b²+t².
            limit = sqrt(1 - sine * sine)
            half = quad(lambda t: u(sqrt(sine * sine + t * t)), 0, limit)[0]
            assert half >= limit
        return q

    weak = trial(0.64, lambda x: 1, True)
    second = trial(0.45, lambda x: 1 / sqrt(1 - 0.2 * x * x), False)
    assert 1.55 < weak < 1.58 and 2.10 < second < 2.36
    fake = trial(0.64, lambda x: 1 + 10 * x**16, True)
    assert (
        abs(fake**3 - float(F(c.read()["outside_shape_bound"]["volume_ratio"]))) < 1e-11
    )
    assert 2.10 < fake < 2.36

    # Direct limiting sphere at the worst accepted inner crossing.
    def cap(x):
        return quad(lambda t: t * t / sqrt(1 - t * t), 0, x)[0]

    assert 2.07 < (cap(1) / cap(0.61)) ** (1 / 3) < 2.092


def test_clock_and_chord_budgets():
    # Ratio error in the general chord survey with lapse error 1% per ball.
    factor3 = F(103, 97) ** 5 * F(101, 99) ** 3
    assert F("1.58") ** 3 * factor3 < F("1.82") ** 3 < F("2.10") ** 3 / factor3
    assert F("1.58") * F(106, 94) < F("1.82") < F("2.10") * F(94, 106)
