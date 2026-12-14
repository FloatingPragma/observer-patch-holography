from fractions import Fraction as F
import json
import sympy as sp

from . import radar_volume as m


def test_control_integral_and_endpoints():
    data = json.loads(m.OUT.read_bytes())
    assert json.loads(json.dumps(m.read())) == data
    assert data["observed_interior_rates"] is data["observed_volume_ratio"] is None
    u = sp.Symbol("u", positive=True)
    f = u**2 * (1 - u**2) ** 3
    assert (
        f.subs(u, 0)
        == f.subs(u, 1)
        == sp.diff(f, u).subs(u, 1)
        == sp.diff(f, u, 2).subs(u, 1)
        == 0
    )
    critical = sp.solve(sp.diff(f, u, 2), u)
    assert len(critical) == 3
    assert all(abs(sp.diff(f, u).subs(u, x)) < sp.Rational(m.L) for x in critical)
    for s, row in zip((-1, 0, 1), data["synthetic_controls"], strict=True):
        assert sp.integrate(3 * u**2 * (1 + s * f) ** 3, (u, 0, 1)) == sp.Rational(
            row["volume_ratio"]
        )
        assert int(row["half_radius_ticks"]) == 256 + s * 27
        assert m.run()[s][0] <= m.volume(s) <= m.run()[s][1]


def test_shell_bounds_by_cubic_quadrature():
    # Integrands of degree five, exact three-point Gauss rule on each side.
    for s in (-1, 0, 1):
        rates = m.sample(s, 8)
        h = sp.Rational(1, 16)
        for k, target in zip((-1, 1), m.bounds(rates, F(2, 256)), strict=True):
            total = 0
            for i, n in enumerate(rates):
                for j, weight in [(-1, 5), (0, 8), (1, 5)]:
                    offset = h * (1 + j * sp.sqrt(sp.Rational(3, 5))) / 2
                    v = sp.Rational(n) + k * (
                        sp.Rational(2, 256) + sp.Rational(m.L) * offset
                    )
                    total += (
                        weight
                        * h
                        / 18
                        * 6
                        * ((h * (2 * i + 1)) ** 2 + offset**2)
                        * v**3
                    )
            assert sp.expand(total) == sp.Rational(target)


def test_resolution():
    small, full = m.run(7), m.run(8)
    assert small[-1][1] > 1
    assert full[-1][1] < F(997, 1000) < 1 < F(1011, 1000) < full[1][0]
    assert full[0][0] < 1 < full[0][1]
    assert (
        m.bounds(m.sample(-1, 8), F(2, 256), F(1, 2))[1]
        > m.bounds(m.sample(0, 8), F(2, 256), F(1, 2))[0]
    )
