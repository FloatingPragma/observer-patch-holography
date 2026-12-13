"""Cross-check sharp comparisons, optical inversions and observer feedback."""

import json
from math import atan, atanh, cosh, exp, sin, pi, sinh, sqrt

import numpy as np
import sympy as sp

from . import read as o


def test_record():
    data = o.read()
    assert data == json.loads((o.HERE / "record.json").read_bytes())
    for row in data["stations"]:
        assert row["contacts"] == dict(strict=6, boundary=24, excluded=6)


def test_real_feedback_and_non_nested_lists():
    h = pi / 3
    raw = o.pulse.archive(h)
    chosen = o.adaptive(h)
    for flags, a in chosen.items():
        if "1" not in flags:
            np.testing.assert_allclose(a, raw[flags], atol=1e-14, rtol=0)
    first = o.pulse.selected(chosen, "1")
    both = o.pulse.selected(chosen, "34")
    # The target strongly depends on the earlier flag.
    assert abs((o.pulse.selected(raw, "34") - both).trace().real - 1 / 16) < 1e-14
    assert np.linalg.det(first).real > np.linalg.det(both).real
    assert abs(np.linalg.eigvalsh(first - both)[0] + 1 / 16) < 1e-14
    q = o.home(-o.ball.X)
    assert abs(o.count(q, both) - o.count(q, first) - 1 / 16) < 1e-14
    # Requiring 1 as well restores genuine list inclusion.
    assert np.linalg.eigvalsh(first - o.pulse.selected(chosen, "134"))[0] > -1e-14


def test_exact_interleaving_determinant():
    a, b, c, d, z = sp.symbols("a b c d z", real=True)
    q = (a + c - b - d) ** 2 - (
        (a - c) ** 2 + (b - d) ** 2 - 2 * (a - c) * (b - d) * (1 - 2 * z)
    )
    assert sp.expand(q / 16 - ((a - b) * (c - d) - (a - c) * (b - d) * z) / 4) == 0
    p = sp.symbols("p", positive=True)
    for dot, lo in [(1, p / 3), (0, 0), (-1, -p / 6)]:
        det = (
            q.subs(
                {
                    a: 1,
                    b: 1 - p,
                    c: 1 - 4 * p / 3,
                    d: 1 - 2 * p,
                    z: sp.Rational(1 - dot, 2),
                }
            )
            / 16
        )
        assert sp.expand(det - lo * (5 * p / 6 - lo)) == 0


def ratio(a, b, c, d):
    return (a - b) * (c - d) / ((a - c) * (b - d))


def test_harmonic_midpoints():
    a, b, c, d = sp.symbols("a b c d")
    y = [1 / (a - x) for x in (b, c, d)]
    assert sp.factor(ratio(a, b, c, d) - (y[1] - y[2]) / (y[0] - y[2])) == 0
    j, k, ell, m = sp.symbols("j k ell m")

    def f(x):
        return (j * x + k) / (ell * x + m)

    assert sp.factor(ratio(*map(f, (a, b, c, d))) - ratio(a, b, c, d)) == 0


def test_static_cross_ratios_and_wrong_affine_clock():
    values = [1, 3 / 4, 2 / 3, 1 / 2]
    assert abs(ratio(*values) - 1 / 2) < 1e-15
    assert ratio(0, 1, 2, 3) == 1 / 4

    # A chosen focal coordinate model uses a chart shorter than the
    # first antipodal distance for negative curvature.
    def inverse(w, k):
        if k == 0:
            return 1 - w
        if k > 0:
            return -np.log(w) / sqrt(k)
        return 2 * atan(1 - w) / sqrt(-k)

    for k in (-1.75, 0, 0.2, 1.5):

        def length(t):
            if k == 0:
                return t
            return (sinh if k > 0 else sin)(sqrt(abs(k)) * t) / sqrt(abs(k))

        a, b, c = np.diff([inverse(w, k) for w in values]) / 2
        assert (
            abs(length(a) * length(c) / (length(a + b) * length(b + c)) - 0.5) < 1e-14
        )
    for k in (0.25, 1, 4):
        t = 1.25
        r = exp(-sqrt(k) * t)
        assert (
            abs(ratio(1, r, r**2, r**3) - 1 / (4 * cosh(sqrt(k) * t / 2) ** 2)) < 1e-14
        )


def test_nonstationary_flat_solution():
    # Same causal graph, varying range for the same normalized reading.
    r = 0.75
    weights = np.array([1, r, r * r, r**3])
    assert ratio(*weights) < 0.25
    times = 1 - weights
    assert np.ptp(np.diff(times)) > 0.1
    assert np.ptp(np.diff(-np.log(weights))) < 1e-14
    x = (1 - r) / (1 + r)
    assert abs(2 * atanh(x) + np.log(r)) < 1e-14
