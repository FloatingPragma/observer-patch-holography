"""Cross-check the two receivers, the moment bound and the one-sided entropy step."""

import json
from math import exp, pi

import numpy as np
from scipy.integrate import quad
import sympy as sp

from . import steady_packet as p


def test_held_records_and_inversion():
    data = json.loads(p.OUT.read_bytes())
    assert data == p.report()
    assert data["energy_over_pi"] == "20480/1001"
    assert data["pulse"]["C_Ey_3"] == "-927/256"
    assert data["pulse"]["D_Bz_2"] == "1148723/630784"
    assert abs(p.gain() - pi / 5) < 1e-14
    assert min(p.hit(0.99) - p.hit(1), p.hit(1) - p.hit(1.01)) > 0.0002
    for j in (1, 2):
        assert abs(data["pulse"]["hits"][j] - data["double_radius"]["hits"][j]) > 0.035
    for q in (0, 1, -927 / 256, 1148723 / 630784):
        measured = np.mean(
            [(1 + exp(-1) * np.cos(p.gain() * q * v)) / 2 for v in (1, -1, 0, 0, 0, 0)]
        )
        assert abs(p.hit(q) - measured) < 1e-14


def test_field_and_pressure():
    x, y, z = xyz = sp.symbols("x y z", real=True)
    r = sp.sqrt(x * x + y * y + z * z)
    f = sp.Function("f")(r)

    def curl(v):
        return sp.Matrix(
            [
                sp.diff(v[(j + 2) % 3], xyz[(j + 1) % 3])
                - sp.diff(v[(j + 1) % 3], xyz[(j + 2) % 3])
                for j in range(3)
            ]
        )

    axis = sp.Matrix([0, 1, 0])
    n = sp.Matrix(xyz) / r
    field = curl(f * axis.cross(sp.Matrix(xyz)) / 2)
    assert sp.simplify(sum(sp.diff(field[j], xyz[j]) for j in range(3))) == 0
    # Compare derivatives of the radial profile after the chain rule.
    q = sp.Symbol("q")
    a = sp.Function("f")(q)
    df = sp.diff(a, q).subs(q, r)
    ddf = sp.diff(a, q, 2).subs(q, r)
    assert sp.simplify(
        field - (f + r * df / 2) * axis + (r * df / 2) * n * y / r
    ) == sp.zeros(3, 1)
    assert sp.simplify(
        curl(field) - (2 * df + r * ddf / 2) * n.cross(axis)
    ) == sp.zeros(3, 1)
    stress = (
        sum((sp.eye(3) / 2 - v * v.T for v in sp.eye(3).columnspace()), sp.zeros(3)) / 3
    )
    assert stress == sp.eye(3) / 6


def test_direct_angular_receiver():
    # At C integrate by parts against the window. At D integrate over
    # the launch direction, before the change to radial coordinates.
    def f(r):
        u = (r - 2) / 2
        v = u * (1 - u)
        return 1 - 10 * u**3 + 15 * u**4 - 6 * u**5, -15 * v**2, -15 * v * (1 - 2 * u)

    def energy(r):
        a, b, _ = f(r)
        return 2 * pi / 3 * r * r * (2 * (a + r * b / 2) ** 2 + a * a)

    assert abs(2 * pi * 8 / 3 + quad(energy, 2, 4)[0] - 20480 * pi / 1001) < 1e-10

    def centre(x):
        t = 3 + x / 2
        a, b, _ = f(t)
        return (15 / 2) * x * (1 - x * x) * t * (a + t * b / 3)

    def remote(x):
        t = 2 + x / 2

        def direction(mu):
            r = np.sqrt(t * t + 1 + 2 * t * mu)
            _, a, b = f(r)
            return (2 * a + r * b / 2) * (1 + t * mu) / r

        return (
            -15
            / 16
            * (1 - x * x) ** 2
            * t
            * quad(direction, (3 - t * t) / (2 * t), 1)[0]
            / 2
        )

    assert abs(quad(centre, -1, 1)[0] + 927 / 256) < 1e-11
    assert abs(quad(remote, -1, 1)[0] - 1148723 / 630784) < 1e-11


def test_moment_and_endpoint_control():
    e, b = sp.symbols("e0:3"), sp.symbols("b0:3")
    e, b = sp.Matrix(e), sp.Matrix(b)
    u = (e.dot(e) + b.dot(b)) / 2
    stress = sp.eye(3) * u - e * e.T - b * b.T
    assert sp.expand(stress.trace() - u) == 0
    assert sp.expand(u - stress[0, 0]) == e[0] ** 2 + b[0] ** 2
    assert (
        sp.expand(
            u**2
            - e.cross(b).dot(e.cross(b))
            - ((e.dot(e) - b.dot(b)) / 2) ** 2
            - e.dot(b) ** 2
        )
        == 0
    )
    t = sp.Symbol("t")
    # A one-sided maximum need not have zero derivative.
    assert sp.diff(-t - t * t, t).subs(t, 0) == -1
    x, y = sp.symbols("x y", positive=True)

    def d(a, b):
        return a * sp.log(a / b)

    mix = (1 - t) * x + t * y
    assert (
        sp.expand_log(
            t * d(y, x) - d(mix, x) - t * d(y, mix) - (1 - t) * d(x, mix), force=True
        ).expand()
        == 0
    )
