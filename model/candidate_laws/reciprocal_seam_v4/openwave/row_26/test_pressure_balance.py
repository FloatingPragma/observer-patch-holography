"""Check the radial equations and keep source reports separate from test metrics."""

import json
from math import isclose, pi
import sympy as s

from . import pressure_balance as p


def test_inputs_and_blanks():
    receipt = p.report()
    assert json.loads(p.OUT.read_bytes()) == receipt
    assert receipt["independent_area_coefficient"] is None
    for case in receipt["cases"]:
        for row in case["caps"]:
            assert isclose(row["source_from_caps"], case["energy"], abs_tol=1e-9)
            assert row["recorded_proper_shell_change"] is None
            assert row["recorded_integrated_radial_residual"] is None
        for eta in (0.19, 1.0, 3.0):
            blank, base, flip, tilt = p.sample(case["energy"], eta)
            assert isclose(blank["combined"], pi * case["energy"])
            assert base["central_residual"] == flip["central_residual"]
            assert isclose(flip["release_r2"], -base["release_r2"])
            assert abs(flip["combined"]) > 1 and abs(base["combined"]) < 1e-10
            assert abs(tilt["combined"]) < 1e-10 and abs(tilt["central_residual"]) > 1


def test_flux_cancels():
    n, pres, flux = 3, 7, 9
    for u in (0.25, 1.0, 2.0):
        g = (1 + u * u) ** 0.5
        means = [g * g * n + u * u * pres + 2 * g * v * flux for v in (u, -u)]
        assert isclose(p.radial(n, *means, u), pres)
        assert not isclose(p.radial(n, means[0], means[0], u), pres)


def test_dynamic_radial_identity():
    # Warped sphere identity G_ab = -2 Hess_ab(r)/r
    # + [2 box(r)/r+(|dr|²−1)/r²] g_ab on the base.
    t, r = s.symbols("t r", positive=True)
    f = s.Function("F")(t, r)
    n = s.Function("N")(t, r)
    coords = (t, r)
    g = s.diag(-n * n, 1 / f)
    inv = g.inv()
    gamma = s.Matrix(
        2,
        2,
        lambda i, j: sum(
            inv[1, k]
            * (
                g[i, k].diff(coords[j])
                + g[j, k].diff(coords[i])
                - g[i, j].diff(coords[k])
            )
            / 2
            for k in range(2)
        ),
    )
    force = r * r * gamma[0, 0] / n**2
    box = -(inv @ gamma).trace()
    gee = (2 * gamma[1, 1] / r + (2 * box / r + (f - 1) / r**2) * g[1, 1]) * f
    assert s.simplify(2 * force - r * (1 - f) - r**3 * gee) == 0
    assert s.simplify(force - r * r * f * n.diff(r) / n) == 0
    # Differentiate shell volume at fixed areal radius and convert to x.
    eps, m = s.symbols("eps m")
    area = 4 * s.pi * r * r / s.sqrt(1 - r * r - 2 * eps * m / r)
    assert (
        s.simplify(
            area.diff(eps).subs(eps, 0) / (1 / s.sqrt(1 - r * r)).diff(r) - 4 * s.pi * m
        )
        == 0
    )
