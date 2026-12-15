"""Independent checks of the equal-speed comparisons and of the clock separation."""

import json

import numpy as np
import sympy as s

from . import crossing_clock as c


def test_launch_and_readings():
    out = c.report()
    saved = json.loads(c.OUT.read_text())
    for name, case in out["cases"].items():
        for j, (t, r) in enumerate(zip(case["signs"], case["readings"], strict=True)):
            old = saved["cases"][name]["signs"][j]
            for field in ("pilot", "stop", "first", "last"):
                for label in ("xy", "norms"):
                    np.testing.assert_allclose(
                        t[field][label], old[field][label], rtol=0, atol=2e-12
                    )
            x = t["input"]
            v = 4 * x / (2 * x * x + 1)
            w = (2 * x * x - 1) * (4 * x**4 + 1) / (8 * x * x * (2 * x * x + 1))
            ph = {"same": (x - 1j) / (x + 1j), "opposite": -1, "changed_contact": 1}[
                name
            ]
            dx = c.contact(x, 1) if name == "same" else 0
            for i in (1, 2):
                a = c.read(t, i)
                np.testing.assert_allclose(
                    [a["speed"], a["weight"], a["energy"], a["shift"], *a["phase"]],
                    [v, w, 2 * np.arctan(0.5 / x**2), dx, ph.real, ph.imag],
                    atol=1e-9,
                    rtol=0,
                )
                assert a["leverage"] > 0.09
        np.testing.assert_allclose(
            case["contrast"], 36 / 85 if name == "same" else 0, atol=5e-10
        )
        np.testing.assert_allclose(
            case["inversion"]["coefficients"],
            [0, 0, 0, 0, float(name == "same"), 0],
            atol=1e-8,
        )
        assert max(abs(a) for a in case["inversion"]["withheld_residual"]) < 2e-9


def test_tangent_is_independent_of_s():
    # Independent fourth order differences on all 24 entries.
    h = 0.0002
    for x in (0.25, 1, 2):
        g = np.array([c.tap.wave(x + a * h) for a in (-2, -1, 0, 1, 2)])
        f = c.profiles(x)
        np.testing.assert_allclose(
            f[1], np.array([1, -8, 0, 8, -1]) @ g / (12 * h), atol=1e-8
        )
        np.testing.assert_allclose(
            f[2], np.array([-1, 16, -30, 16, -1]) @ g / (12 * h**2), atol=2e-6
        )


def test_generator_and_changed_gain():
    one, two = c.tap.words(False), c.tap.words(True)
    t = c.prepare(one, two, 1)
    for sector, key in ((one, "pilot"), (two, "last")):
        f = c.profiles(1)[1]
        g = c.tap.wave(0)
        if key == "pilot":
            a = np.array([f[w.index(2)] for w in sector.words])
            hit = [w.index(2) == c.tap.TAP for w in sector.words]
        else:
            bc = [(w.index(2), w.index(3)) for w in sector.words]
            a = np.array([g[min(i, j)] * f[max(i, j)] for i, j in bc])
            hit = [i == c.tap.TAP and j == i + 1 for i, j in bc]
        norm = np.linalg.norm(a)
        native = sector.evolve(2, a / norm)
        np.testing.assert_allclose(
            c.unpack(t[key])[1, 1, 0], norm * native[hit][0], atol=2e-12
        )
    t["last"]["xy"][1][1][0][0] += 0.002
    assert abs(c.read(t)["shift"] - c.read(t, 2)["shift"]) > 0.002


def test_symbolic_reduction():
    x, j = s.symbols("x j", positive=True)
    v = 4 * x / (2 * x * x + 1)
    q = 4 * (2 * x * x + 1) / (4 * x**4 + 1)
    w = s.factor(-2 * s.diff(v, x) / q / v**2)
    k = 2 * j / ((x * x + j * j / 4) * q)
    y = 4 * x * x + 1 / x**2
    dual = {x: 1 / (2 * x)}
    assert s.simplify(v - v.subs(dual)) == s.simplify(w + w.subs(dual)) == 0
    assert (
        s.factor((k - k.subs(dual)) / w - 8 * j * (j**2 - 2) / (j**4 + 4 + y * j * j))
        == 0
    )
    # Three speeds first separate a common term and both scattering weights.
    r = 8 * j * (j**2 - 2) / (j**4 + 4 + y * j * j)
    a = s.Matrix(
        [
            [1, r.subs({j: 2, x: i}), r.subs({j: 1, x: i}) + r.subs({j: 3, x: i})]
            for i in (1, 2, 3)
        ]
    )
    assert a.det() != 0


def test_injected_and_omitted_terms():
    table = c.report()["cases"]["same"]["readings"]
    mat = c.matrix(table)
    chosen = np.array([0.31, -0.08, 0.027, -0.031, 0.5, 0.25])

    def inject(y):
        return [dict(row, shift=z) for row, z in zip(table, y, strict=True)]

    mock = inject(mat @ chosen)
    np.testing.assert_allclose(c.recover(mock)["coefficients"], chosen, atol=5e-12)
    assert max(abs(x) for x in c.recover(mock)["withheld_residual"]) < 1e-12
    clean = c.signals(inject(mat[:, :4] @ chosen[:4]))
    np.testing.assert_allclose(clean, 2 * chosen[2] + np.pi * chosen[3], atol=5e-10)
    # A third target shape spoils the independent speed, even with six free numbers.
    z = np.array([c.contact(q, 3) for x in c.PAIRS for q in (x, 1 / (2 * x))])
    assert max(abs(x) for x in c.recover(inject(z))["withheld_residual"]) > 0.0001
