"""Finite Q-strip launch controls and an unresolved interior band."""

import json
from pathlib import Path

import sympy as sp

from . import q_release


def test_calibrated_pilot_columns_and_thresholds():
    data = json.loads(Path(__file__).with_name("q_strip.json").read_text())
    p, _, _, _ = q_release.apparatus()
    g = p.chart
    assert data["manifest"] == p.faces["runs"]["level202-r3000"]
    sources = [tuple(d) for d in data["source_darts"]]
    assert [(g.index[d], g.index[d[::-1]]) for d in sources] == [
        (3, 12),
        (3, 1),
        (3, 10),
    ]
    # Six times the canonical momentum increment per chart weight.
    # Columns correspond to phases s = 1/6 out of M. Include the return face.
    incidence = sp.Matrix([[1, 0, 0], [-1, -1, -1], [0, 1, 0], [0, 0, 1]])
    weight = sp.diag(*(g.area[f] for f in (12, 3, 1, 10)))
    assert weight == sp.diag(1, 2, 1, 1)
    launch = weight.inv() * incidence
    assert launch[:3, :].det() == sp.Rational(1, 2)
    assert set(data["trials"]) == {"AD", "AC", "BD", "BC"}
    for trial in data["trials"].values():
        values = {}
        for key, command in data["pulse_multiples"].items():
            readings = list(map(sp.Rational, trial["response"][key][:4]))
            assert readings == list(launch * sp.Matrix(command))
            values[key] = readings[:3]
        measured = sp.Matrix([values[k] for k in ("Q", "AB", "uniform")])
        assert abs(measured.det()) == 2
        for drive, threshold in (("uniform", 2), ("equal_flux", sp.Rational(3, 2))):
            a, b, c = values[drive]
            assert min(a, b, c) > 0 and a + b == b + c == threshold


def test_two_hidden_breaks_preserve_every_endpoint_velocity():
    # A C² taper. On the middle third every pilot vanishes, so Z can move.
    t = sp.Symbol("t")
    a, b, z0, z1 = sp.symbols("a b z0 z1", positive=True)
    ramp = 10 * t**3 - 15 * t**4 + 6 * t**5
    assert sp.factor(ramp.diff(t)) == 30 * t**2 * (t - 1) ** 2
    for stop in (0, 1):
        assert ramp.subs(t, stop) == stop
        assert all(ramp.diff(t, n).subs(t, stop) == 0 for n in (1, 2))
    left = a * (1 - ramp.subs(t, 3 * t))
    right = b * ramp.subs(t, 3 * t - 2)
    z = z0 + (z1 - z0) * ramp.subs(t, 3 * t - 1)
    lo, hi = sp.Rational(1, 3), sp.Rational(2, 3)
    assert (left.subs(t, 0), right.subs(t, 1)) == (a, b)
    assert left.subs(t, lo) == right.subs(t, hi) == 0
    assert (
        sp.integrate(-left.diff(t), (t, 0, lo))
        + sp.integrate(right.diff(t), (t, hi, 1))
        == a + b
    )
    assert sp.integrate(z.diff(t), (t, lo, hi)) == z1 - z0
    for pilot, normalization in ((left, z0), (sp.Integer(0), z), (right, z1)):
        assert pilot**2 * normalization.diff(t) == 0
