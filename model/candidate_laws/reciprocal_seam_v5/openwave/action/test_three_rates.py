"""Three ideal one-visit observables separate the two common coefficients."""

from flint import arb, ctx
from sympy import Poly, Rational, expand, symbols

from . import lifts, polarization


def test_elimination():
    # x_q^2 = 1/16 + q^4 * z.  Integer phase offsets m,n.
    z, m, n, h = symbols("z m n h")
    a = Rational(1, 16) + z
    b = Rational(1, 16) + 81 * z
    lhs = h**2 * a * b - m**2 * b - n**2 * a
    eliminated = Poly(expand(lhs**2 - 4 * m**2 * n**2 * a * b), z)
    assert eliminated.degree() == 4 and eliminated.LC() == 81**2 * h**4
    same = Poly(m**2 * b - n**2 * a, z)
    assert expand(16 * same.nth(0) - same.nth(1)) == -80 * m**2
    assert expand(81 * 16 * same.nth(0) - same.nth(1)) == -80 * n**2


def test_two_rate_rival():
    site, bank = polarization.registration()
    single = lifts.shortest()[0]
    assert tuple(single.homes) == (1510291373, 1510291365) and single.q == 1
    assert tuple(site["homes"]) == (1513561408, 1513561920)
    p, s = polarization.read(1)
    assert abs(p - bank[0]) < 1.75e-7
    with ctx.workprec(192):
        g = arb.pi() / 4
        r = arb(1) / 216
        w1 = (g * g + r * r).sqrt()
        w3 = (g * g + 81 * r * r).sqrt()
        scale = arb.pi() / w3 - 1
        assert scale > 2
        for k in (1, scale):
            sharp = (g * (k * w3).sin() / w3) ** 2
            assert abs(sharp - p) < arb("1e-13")
            assert abs(sharp * 9 * r / g + arb(1) / 2 - s) < arb("1e-13")
        real = (g * w1.sin() / w1) ** 2
        rival = (g * (scale * w1).sin() / w1) ** 2
        assert abs(real - single.p) < arb("1.75e-7")
        assert rival - single.p > arb(".00435")
        assert abs(2 * (s - 0.5) / (9 * p) - 1 / (27 * arb.pi())) < arb("1e-13")
