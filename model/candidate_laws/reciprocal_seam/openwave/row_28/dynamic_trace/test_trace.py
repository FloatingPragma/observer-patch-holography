"""The metric components and the accelerations come from independent contractions."""

from fractions import Fraction as F
import json
import pytest
import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_28.dynamic_trace import read
from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell import (
    metric as linear,
)


def test_replay_and_no_wrap():
    assert read.record() == json.loads((read.HERE / "record.json").read_bytes())
    with pytest.raises(ValueError):
        read.budget(192, 120, 128)
    with pytest.raises(ValueError):
        read.trace(F(1), 0, 0)


def test_spherical_einstein_components():
    # A general evolving radial metric, without imposing the vacuum equation.
    t, r, u, v = x = s.symbols("t r u v", positive=True)
    f = s.Function("f")(t, r)
    n = s.Function("n")(t, r)
    g = [-(n**2), 1 / f, r**2, r**2 * s.sin(u) ** 2]

    def gamma(k, i, j):
        return (
            (g[k].diff(x[j]) if k == i else 0)
            + (g[k].diff(x[i]) if k == j else 0)
            - (g[j].diff(x[k]) if i == j else 0)
        ) / (2 * g[k])

    def ric(i):
        return sum(
            gamma(j, i, i).diff(x[j])
            - gamma(j, i, j).diff(x[i])
            + sum(
                gamma(j, i, i) * gamma(k, j, k) - gamma(k, i, j) * gamma(j, i, k)
                for k in range(4)
            )
            for j in range(4)
        )

    mixed = [ric(i) / g[i] for i in range(4)]
    rest = -mixed[0] + sum(mixed) / 2
    radial = mixed[1] - sum(mixed) / 2
    assert s.simplify(rest * r**2 - 1 + f + r * f.diff(r)) == 0
    assert s.simplify(radial * r**2 - 2 * r * f * n.diff(r) / n + 1 - f) == 0
    acceleration = -gamma(1, 0, 0) / n**2
    assert s.simplify(acceleration + f * n.diff(r) / n) == 0
    w = s.Symbol("sinh_chi", positive=True)

    def moving(sign):
        vel = [s.sqrt(1 + w * w) / n, sign * w * s.sqrt(f)]
        return (
            -sum(gamma(1, i, j) * vel[i] * vel[j] for i in range(2) for j in range(2))
            / r
        )

    Z = (acceleration / r - (moving(1) + moving(-1)) / 2) / w**2
    assert s.simplify(2 * Z - rest - radial) == 0


def test_nonspherical_linear_control():
    # Static-patch de Sitter at first order in Lambda, superimposed on
    # the time-dependent unit-ball source of the OW-26 metric check.
    L = s.Symbol("L")
    la = L * linear.r2 / 3
    h = linear.metric(la, s.zeros(3, 1), L * linear.X * linear.X.T / 3)
    base = linear.read(h)
    R = linear.R
    assert s.expand(base["released"] - L * R / 3) == 0
    assert s.expand(base["boundary"] + L * R**3) == 0
    assert s.expand(base["energy"] - L * R**3 / 3) == 0
    unit = linear.read(h + linear.compact(1))
    a = unit["released"].subs(R, 1)
    b = (base["released"] - 1 / R**2).subs(R, 2)
    assert s.expand(read.trace(8, a, b / 2) - L) == 0


def test_rim_contamination_and_gain():
    q = F(27, 8)
    x, y = F(-31, 16), F(-229, 432)
    L = read.trace(q, x, y)
    # Change only the unresolved stress at the outer station.
    assert read.trace(q, x, y - F(1, 27)) == L - 3 * q / (27 * (q - 1))
    # Time scaling survives. Radius scaling cancels.
    assert read.trace(q, x / 4, y / 4) == L / 4
    assert read.trace((F(30, 20)) ** 3, x, y) == L
