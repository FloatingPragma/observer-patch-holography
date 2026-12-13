"""Check the radial Einstein component, the off-shell control and the return slope."""

import json
from math import acos, sin, sqrt

import numpy as np
import sympy as sp

from . import read as source


def test_receipt():
    data = source.read()
    assert data == json.loads((source.HERE / "record.json").read_bytes())
    assert data["outward_thirds"] == [0, 6, 0]
    assert data["missing_last_circulations"] == [[6, 1], [7, -1]]
    assert data["charged"] == data["empty"]
    assert [r["slope_square"] for r in data["charged"]] == [3, 3]
    assert data["changed_station"]["slope_square"] == 1.5625


def test_radial_equation():
    # Directly contract the curvature, independently of the pressure formula.
    r, t = sp.symbols("r t", positive=True)
    P = sp.Function("P", positive=True)(r)
    N = sp.Function("N", positive=True)(r)
    g = [-N * N, 1 / (P * P), r * r, r * r * sp.sin(t) ** 2]

    def d(x, i):
        return sp.diff(x, r if i == 1 else t) if i in (1, 2) else 0

    ids = range(4)

    def christ(i, j, k):
        return (
            (d(g[i], j) if i == k else 0)
            + (d(g[i], k) if i == j else 0)
            - (d(g[j], i) if j == k else 0)
        ) / (2 * g[i])

    def rr(i):
        return (
            sum(
                d(christ(k, i, i), k)
                - d(christ(k, i, k), i)
                + sum(
                    christ(k, k, j) * christ(j, i, i)
                    - christ(k, i, j) * christ(j, i, k)
                    for j in ids
                )
                for k in ids
            )
            / g[i]
        )

    rad = rr(1) - sum(rr(i) for i in ids) / 2
    J = sp.diff(r / N, r) * P * N
    assert sp.simplify(2 * P * J - 3 * P**2 + 1 + r * r * rad) == 0


def test_signed_return():
    # At the selected radius the colour and vacuum formulas agree on the blank.
    a, delta = sp.symbols("a delta", real=True)
    psi = -2 * sp.atan(a * sp.sin(delta) / (1 - a * sp.cos(delta)))
    slope = 1 - sp.diff(psi, delta).subs(delta, 0)
    assert sp.simplify(slope - (1 + a) / (1 - a)) == 0
    assert sp.simplify(slope.subs(a, 2 - sp.sqrt(3)) ** 2 - 3) == 0
    # Additional angles, including an approach to the axis.
    n, v = [source.area.ports.trial(i)[0] for i in (0, 1)]
    edge = acos(n @ v)
    sites = json.loads((source.HERE / "record.json").read_bytes())["sites"]
    f = source.ElectricField(zip(sites, sites[1:]))
    for fraction in (1 / 3, 1 / 7, 1 / 32):
        angle = edge * fraction
        other = (sin(edge - angle) * n + sin(angle) * v) / sin(edge)
        assert np.isclose(np.linalg.norm(other), 1)
        got = source.circuit(f, sites, sqrt(2 / 3), n, other)
        assert abs(got["slope_square"] - 3) < 1e-10


def test_mass_and_displacement_controls():
    # Electrovac trial gives arbitrary mass contributions and known field response.
    m, z = sp.symbols("m z", real=True)
    F = sp.Rational(1, 3) - 2 * m + z
    P = sp.sqrt(F)
    J = (1 - 3 * m + 2 * z) / P
    assert sp.simplify(2 * P * J - 3 * P**2 - 1 - z) == 0
    assert sp.simplify(J**2 - 3 - 3 * z - (J - 3 * P) ** 2) == 0
    beta, L = sp.symbols("beta L", real=True)
    h = sp.diff(J.subs(m, beta * z) ** 2, z).subs(z, 0)
    assert sp.simplify(h - 3) == 0
    # If the station moves, unchanged J is admissible at L = Λ r² = 2-z.
    P = 1 / sp.sqrt(3)
    J = sp.sqrt(3)
    assert sp.simplify(2 * P * J - 3 * P**2 - (L - 1 + z)).subs(L, 2 - z).expand() == 0
