"""Independent curvature and clock checks for the examples in CURVATURE.md."""

import json

import pytest
import sympy as sp
from . import curvature as c


def test_examples():
    saved = json.loads((c.HERE / "curvature.json").read_bytes())
    out = c.report()
    assert out["chart"] == saved["chart"]
    assert out["traveller"] == saved["traveller"]
    assert out["traveller"]["upper_ticks"] == 1.2567
    for model, ref in zip(out["examples"], saved["examples"], strict=True):
        first, last = model["predictions"]
        for item, archived in zip((first, last), ref["predictions"], strict=True):
            assert item == pytest.approx(archived, abs=1e-10)
        for key in ("volume_ratio", "area_ratio"):
            assert (last[key] > first[key]) == (model["epsilon"] > 0)


def test_bad_crossing():
    chart = json.loads((c.HERE / "route.json").read_bytes())
    chart["coordinates"][-6][1:] = [0, 0, 0]
    with pytest.raises(ValueError, match="spacelike"):
        c.clock(chart)
    with pytest.raises(ValueError, match="timelike"):
        c.segment_upper([0, 0], [1, 1])


def test_from_connection():
    """Calculate curvature from the metric and its inverse, including variable axis rate."""
    t, x, y, z = u = sp.symbols("t x y z", real=True)
    a, b = sp.symbols("a b")
    f = sp.Function("f")(t)
    k = a + b * t
    r2 = x * x + y * y + z * z
    F = f + k * r2
    eta = (-1, 1, 1, 1)
    dim = range(4)
    diag = [s / F**2 for s in eta]

    def derivative(i, j, slot):
        return sp.diff(diag[i], u[slot]) if i == j else 0

    gamma = {
        (i, j, slot): (
            derivative(i, j, slot) + derivative(i, slot, j) - derivative(j, slot, i)
        )
        / (2 * diag[i])
        for i in dim
        for j in dim
        for slot in dim
    }

    def riemann(i, j, slot, m):
        return (
            sp.diff(gamma[i, m, j], u[slot])
            - sp.diff(gamma[i, slot, j], u[m])
            + sum(
                gamma[i, slot, p] * gamma[p, m, j] - gamma[i, m, p] * gamma[p, slot, j]
                for p in dim
            )
        )

    ricci = sp.Matrix(4, 4, lambda j, m: sum(riemann(i, j, i, m) for i in dim))
    tensor = F**2 * (ricci - sp.diag(*eta) * sum(eta[i] * ricci[i, i] for i in dim) / 2)
    nominal = tensor.subs(f, 1).doit()
    assert sp.simplify(nominal[0, 0] - 12 * k - 3 * b**2 * r2**2) == 0
    for i in (1, 2, 3):
        assert sp.simplify(nominal[0, i] - 4 * b * F.subs(f, 1) * u[i]) == 0
        assert (
            sp.simplify(nominal[i, i] + 8 * k - 4 * k * k * r2 + 3 * b * b * r2**2) == 0
        )
    assert sp.simplify(nominal[1, 2]) == 0
    origin = {x: 0, y: 0, z: 0}
    tidal = -(f**2) * riemann(1, 0, 1, 0).subs(origin)
    assert sp.simplify(tidal - (2 * f * k + f.diff(t) ** 2 - f * f.diff(t, 2))) == 0
    null = (tensor[0, 0] + 2 * tensor[0, 1] + tensor[1, 1]).subs(origin)
    assert sp.simplify(null - 2 * f * (f.diff(t, 2) + 2 * k)) == 0


def test_cone_margin():
    from . import cones

    assert cones.report() == json.loads((c.HERE / "cones.json").read_bytes())
    # Loosen the admissible band. A real near-null pair escapes the bound.
    with pytest.raises(ValueError, match="insufficient separation"):
        cones.certify(json.loads((c.HERE / "route.json").read_bytes()), 4000)
    with pytest.raises(ValueError, match="cone budget"):
        cones.alternatives(rate=1_000_000)


def test_same_rate_density_different_tides():
    t, h = sp.symbols("t h", real=True)
    for power, slope, w, tide in [
        (sp.Rational(2, 3), 3, 0, -2),
        (2, 1, sp.Rational(-2, 3), 2),
    ]:
        a = (1 + slope * h * (t - 53)) ** power
        expansion = sp.simplify(a.diff(t) / a)
        assert expansion.subs(t, 53) == 2 * h
        density = 3 * expansion**2
        pressure = -2 * expansion.diff(t) - density
        assert sp.simplify(pressure - w * density) == 0
        assert sp.simplify((a.diff(t, 2) / a).subs(t, 53) - tide * h**2) == 0
