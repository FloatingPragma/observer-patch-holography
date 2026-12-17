"""A variable enclosed profile can fit the entire band for either vacuum term."""

import json
from fractions import Fraction as F

from flint import arb, ctx
from sympy import Rational, diff, factor, log, symbols

from . import ruler


def test_stations():
    data = json.loads(ruler.OUT.read_bytes())
    for guide in ("guide", "fork"):
        rows = data[guide]["plus"]["stations"][:3] + [data["further"][guide]]
        for j, row in zip((1, 2, 3, 6), rows, strict=True):
            direct = row["direct"]
            assert direct["source_writes"] == direct["range"] == j
            assert F(direct["prompt_probability"]) == F(9, 5 * 4**j)
            tick = F(row["clock"], data["attempts"])
            y = 1 - F(9, 10 * j)
            assert 2 * (tick - F(1, 200)) ** 2 < y < 2 * (tick + F(1, 200)) ** 2


def test_static_identities():
    x, c, vac = symbols("x c L", positive=True)
    k = Rational(9, 10)
    u, t = x - k, c - k + k * log(x)
    a = u - t
    mu = k * a / x - vac * a**3
    f = 1 - k / x
    assert factor(1 - mu / a - vac * a**2 - f) == 0
    assert factor(diff(a, x) - f) == 0
    assert factor(diff(mu, x) - k * t / x**2 + 3 * vac * a**2 * f) == 0

    def radial(expr):
        return diff(expr, x) / f

    h = k * t / (x * u * a**2)
    n = 4 - 2 * t / u - k * (a / u) ** 2 / t
    assert factor(radial(mu) / a**2 - h + 3 * vac) == 0
    assert factor(a * radial(h) + n * h) == 0
    # Einstein convention in the note, stresses multiplied by 8 pi G.
    rho = (1 - f - a * radial(f)) / a**2 - 3 * vac
    tangential = radial(f) / a + radial(radial(f)) / 2 + 3 * vac
    assert factor(rho - h + 3 * vac) == 0
    assert factor(rho + tangential - n * h / 2) == 0
    assert n.subs({x: 1, c: Rational(95, 100)}) == -Rational(3, 2)
    assert n.subs({x: 1, c: Rational(98, 100)}) == Rational(39, 20)
    assert factor(2 * tangential - (n - 2) * h - 6 * vac) == 0


def test_continuous_band():
    # Uniform in L. Each x ball covers one closed subinterval, including endpoints.
    with ctx.workprec(128):
        k = arb(9) / 10
        vac = arb(1, 1) / 200000
        for i in range(500, 3000):
            x = arb(2 * i + 1, 1) / 1000
            u = x - k
            for c in (95, 98, 99):
                t = arb(c) / 100 - k + k * x.log()
                a = u - t
                assert a > 0 and k / x - vac * a**2 > 0
                h = k * t / (x * u * a**2)
                assert h - 3 * vac > 0
                if c in (98, 99):
                    n = 4 - 2 * t / u - k * (a / u) ** 2 / t
                    assert n > 0 and (4 - n) * h > 12 * vac
                    if c == 99:
                        # Positive factors separately avoid widening their
                        # product at the innermost, rapidly varying radius.
                        assert n > 2 and h > 0
