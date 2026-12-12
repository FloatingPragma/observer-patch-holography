"""Exact shift, angular and pressure controls for the released shell."""

import sympy as s

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell import (
    metric as m,
)


def test_spherical_moments():
    assert m.integral(1) == m.R**2
    assert m.integral(m.x**2 * m.y**2) == m.R**6 / 15
    assert m.integral(m.r2**2, True) == m.R**7 / 7
    assert m.integral(m.z**5 * m.x**2) == 0


def test_shift_and_tidal_asymmetry():
    q = s.Symbol("q")
    h = m.polynomial(q)
    row = m.read(h)
    assert row["released"] == -q * m.R
    assert s.expand(row["boundary"] - 2 * m.R**3 * (q - 1)) == 0
    _, _, a = m.fields(h)
    along_x = a[0].subs({m.x: m.R, m.y: 0, m.z: 0, m.t: 0})
    along_y = a[1].subs({m.x: 0, m.y: m.R, m.z: 0, m.t: 0})
    assert s.simplify(along_x - along_y) == 2 * m.R
    # Independent tidal tensor at the origin. The anisotropy is physical.
    jac = a.jacobian(m.X)
    tidal = -(jac + jac.T + h[1:, 1:].diff(m.t, 2)) / 2
    centre = tidal.subs(dict.fromkeys(m.coords, 0))
    assert centre[0, 0] - centre[1, 1] == -2


def test_smooth_join():
    b = s.Symbol("b")
    gap = m.compact(b) - 2 * s.diag(b, 1, 1, 1) / s.sqrt(m.r2)
    # Test all angles without selecting axes. The dummy radius scales a unit ray.
    u = s.Symbol("u", positive=True)
    # Parameterize a unit vector rationally. Continuity covers the omitted pole.
    a, c = s.symbols("a c", real=True)
    ray = u * s.Matrix([2 * a, 2 * c, 1 - a * a - c * c]) / (1 + a * a + c * c)
    assert s.factor(ray.dot(ray)) == u**2
    pattern = gap.subs(s.sqrt(m.r2), u).subs(
        dict(zip(m.X, ray, strict=True)), simultaneous=True
    )
    for term in pattern:
        assert s.factor(term.subs(u, 1)) == 0
        assert s.factor(term.diff(u).subs(u, 1)) == 0


def test_shared_survey_opposite_release_and_gauge():
    rows = m.run()
    assert rows["tilted"]["one_boost"] > 0 > rows["tilted"]["normal"]
    gauge = rows["gauge"]
    assert gauge["coordinate"] == -m.R and gauge["released"] == 0
    b = s.Symbol("b")
    rim, ext = rows["interior"], rows["exterior"]
    assert rim["integrated_trace"].subs(b, 1) == -s.Rational(64, 105)
    assert rim["static_shortcut"].subs(b, 1) == -s.Rational(73, 105)
    assert b not in ext["survey"].free_symbols
    for gain in (-1, 0, 1, 2):
        assert ext["released"].subs(b, gain) == -gain / m.R**2
        assert ext["boundary"].subs(b, gain) == 2 * (gain - 1)
