"""Independent shell integration and enclosing fractions for the two surveys."""

from fractions import Fraction as F
import json
from math import cos, factorial, sin

from scipy.integrate import quad

from .history_check import compare
from . import lens_ruler as m

DATA = json.loads(m.OUT.read_bytes())


def trig(x, odd=False):
    # The alternating series decreases in magnitude on this domain.
    assert 0 <= x <= F(6, 5)

    def partial(n):
        return sum(
            (-1) ** i * x ** (2 * i + odd) / factorial(2 * i + odd)
            for i in range(n + 1)
        )

    return partial(9), partial(10)


def lens_interval(b, x):
    h = b * x / 2
    c, C = trig(b)
    s, S = trig(b, True)
    r, R = trig(h, True)
    t, T = trig(h)
    return 1 - (h - c * c * r / T) / (b - S * C), 1 - (h - C * C * R / t) / (b - s * c)


def test_replay_and_range():
    compare(m.read(), DATA, ())
    assert m.fraction(0, F(8, 5)) == F(".056")
    lo, hi = lens_interval(F(".95"), F(".8"))
    assert F(".48651222") < lo < hi < F(".48651223") < F(".487")
    assert DATA["measured_overlap"] is DATA["measured_angle"] is None


def test_area_calibrations():
    # Classical rational bounds on pi. Angular comparisons use cos(θ).
    pi0, pi1 = F("3.1415926"), F("3.1415927")
    for name, rows in DATA["full_strength"].items():
        reciprocal = name == "reciprocal"
        a, b, c, d, h0, h1 = map(
            F,
            ("0.35261", "0.35447", "0.29638", "0.29862", "65.96", "66.25")
            if reciprocal
            else ("0.36316", "0.36618", "0.30918", "0.31289", "67.56", "68.03"),
        )
        assert [r["increment"] for r in rows] == [0.147, 0.1504214853, 0.154]
        for r in rows:
            z = F(str(r["increment"]))
            for direction in [-1, 1]:
                u = F(str(r["angular_radius"])) + direction * F(1, 10**9)
                q, Q = trig(u)
                s, S = trig(u, True)
                low, high = (
                    ((1 + z) * s * s, (1 + z) * S * S) if reciprocal else (5 * z, 5 * z)
                )
                if direction < 0:
                    assert 9 * (u - q * s) ** 2 < 4 * low**3
                else:
                    assert 9 * (u - Q * S) ** 2 > 4 * high**3
                lo, hi = lens_interval(u, F(1))
                assert a < lo < hi < b
                assert c < 1 / (2 * (1 + Q)) < 1 / (2 * (1 + q)) < d
                assert (
                    trig(h1 * pi0 / 180)[1]
                    < q / (1 + q)
                    < Q / (1 + Q)
                    < trig(h0 * pi1 / 180)[0]
                )
                assert max(abs(F(str(r["lens"])) - x) for x in (lo, hi)) < F(1, 10**8)
    assert F(".35447") + 2 * F(".0043") < F(".36316")
    assert F(".29862") + 2 * F(".0052") < F(".30918")
    assert F("66.25") + 2 * F(".65") < F("67.56")


def test_independent_shells():
    # Resolve each shell's solid angle about the first centre by the
    # spherical cosine law with a fixed direction to the second centre.
    for b in (0.01, 0.5, 0.95):
        for x in (0.25, 0.8, 1, 1.6, 1.99):
            d = b * x

            def accepted(r):
                stop = (cos(b) - cos(r) * cos(d)) / (sin(r) * sin(d))
                return min(1, max(0, (1 - stop) / 2)) * sin(r) ** 2

            v = quad(accepted, 0, b, points=[abs(d - b)], epsabs=1e-18)[0]
            total = quad(lambda r: sin(r) ** 2, 0, b)[0]
            assert abs(v / total - m.fraction(b, x)) < 1e-9
        assert abs(m.fraction(b, 0) - 1) < 1e-12
        assert abs(m.fraction(b, 2)) < 1e-12


def test_without_known_separation():
    # Verify the inverse tangent enclosure at the two extremal corners.
    for name, rows in DATA["unknown_placement"].items():
        low, high = map(
            F, (".40760", ".41680") if name == "reciprocal" else (".38242", ".39452")
        )
        for row in rows:
            b = F(str(row["angular_radius"]))
            h = F(str(row["half_separation"]))
            c = 1 - 2 * F(str(row["rim"]))
            e = F(1, 10**9)
            t = F(1, 10**8)
            s, S = trig(b - e, True)[0], trig(b + e, True)[1]
            q, Q = trig(b + e)[0], trig(b - e)[1]
            assert (
                trig(h - t, True)[1] / trig(h - t)[0]
                < c * s / Q
                < c * S / q
                < trig(h + t, True)[0] / trig(h + t)[1]
            )
            p = 1 - (h + t - c * s * q) / (b - e - S * Q)
            u = 1 - (h - t - c * S * Q) / (b + e - s * q)
            assert low < p < F(str(row["lens"])) < u < high
    assert F(".39452") + 2 * F(".0065") < F(".40760")
