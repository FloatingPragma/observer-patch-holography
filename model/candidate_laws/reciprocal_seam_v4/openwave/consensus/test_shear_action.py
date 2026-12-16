"""Source stencil and action recovery, including additional wave solutions."""

import json
import numpy as np
import pytest
import sympy as s

from . import shear_action as m


def test_harmonic_controls():
    x, y, z, mu = s.symbols("x y z mu")
    f = x * z**2 - x**3 / 3
    g = y * z

    def lap(t):
        return sum(s.diff(t, u, 2) for u in [x, y, z])

    assert lap(f) == lap(g) == 0

    def stress(i):
        return (
            s.diff(f, i) * s.diff(g, z)
            + s.diff(f, z) * s.diff(g, i)
            - mu * s.diff(2 * f * g, i, z)
        )

    v = s.expand(stress(y).diff(x) - stress(x).diff(y))
    assert v == x * x + z * z
    assert lap(v) == 4
    records = m.base.s.apparatus(m.H * 2)
    table, gains = m.menu(records)
    p = m.STEP * np.array([1.0, 2.0, -1.0])
    values = m.profiles(table, p) / gains
    subst = dict(zip((x, y, z), p, strict=True))
    np.testing.assert_allclose(
        values, [float(q.subs(subst)) for q in (f, g)], atol=1e-14, rtol=0
    )
    assert abs(m.pair(table, p, p) - np.prod(values) * gains.prod()) < 1e-15
    erased = m.base.s.forget(records)
    assert np.max(abs(m.base.s.ordered(erased))) < 1e-14
    with pytest.raises(ValueError, match="phase calibration"):
        m.menu(erased)
    with pytest.raises(ValueError):
        m.profiles(table, [1, 0, 0])


def test_seven_checks():
    for entry in (m.report(), json.loads(m.OUT.read_text())):
        for d in entry["terminal"]["panel"]:
            x, _, z = d["point"]
            assert abs(d["value"] - x * x - z * z) < 1e-13
            assert abs(d["one"] - d["value"] - m.STEP**2 / 3) < 1e-13
            assert abs(d["two"] - d["value"] - 4 * m.STEP**2 / 3) < 1e-13
        assert abs(entry["terminal"]["laplacian"] - 4) < 1e-11
        ctrl = entry["supplied_metric"]
        assert ctrl["fit"] == "{(3/2, 1/16, b2)}"
        assert ctrl["no_front"] == "{(0, b1)}"
        assert ctrl["with_wave"] == "{(3/2, 1/16)}"


@pytest.mark.parametrize("order", [1, 2, 4])
def test_overlapping_actions(order):
    # Arbitrary homogeneous contamination: the first coefficient survives.
    C = s.Rational(1, 14)
    kappa = s.Rational(7, 8)
    roots = [-(2 ** (i + 1)) for i in range(order)]
    b = -sum(s.Rational(1, q) for q in roots)
    particular = [kappa * (C - 4 * b), 4 * kappa] + [0] * (2 * order)
    values = [
        a + sum(r**j * (index + 1) for index, r in enumerate(roots))
        for j, a in enumerate(particular)
    ]
    answer = next(iter(m.recover(values, C, order)))
    assert answer[:2] == (kappa, b)
    # Without a homogeneous wave, every higher coefficient is free.
    bare = next(iter(m.recover(particular, C, order)))
    assert bare[:2] == (kappa, b)
    assert all(t.is_Symbol for t in bare[2:])
    with pytest.raises(ValueError):
        m.recover(values[:-1], C, order)
