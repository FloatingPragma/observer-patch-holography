"""Enclose the lowest line from direct two-word rotations and test the scalar ambiguity."""

from itertools import permutations
import json
from pathlib import Path

from mpmath.ctx_iv import MPIntervalContext
import numpy as np

from ...runner import check
from . import induced

DATA = json.loads(Path(induced.__file__).with_suffix(".json").read_bytes())
iv = MPIntervalContext()
iv.dps = 35


def test_replay():
    check(induced.read(), DATA)
    assert DATA["outer_mixed_without_first"] > 0.0055
    assert DATA["cases"]["broad"]["positive"]["return24"] < 0.48
    assert DATA["cases"]["fine"]["positive"]["return24"] > 0.99


def det(a):
    s = 0
    for p in permutations(range(4)):
        z = (-1) ** sum(x > y for j, x in enumerate(p) for y in p[j + 1 :])
        for i, j in enumerate(p):
            z *= a[i, j]
        s += z
    return s


def exact_rotation(u):
    g = iv.pi / 4
    d = [
        iv.mpf(sum((1 if i > j else -1) * u[j] for j in range(3))) / 27
        for i in range(4)
    ]

    def layer(edges):
        m = iv.matrix(4)
        for i in range(4):
            m[i, i] = iv.exp(-iv.j * d[i])
        for i in edges:
            j = i + 1
            delta = (d[j] - d[i]) / 2
            w = iv.sqrt(g * g + delta * delta)
            a = iv.exp(-iv.j * (g + (d[i] + d[j]) / 2))
            b = a * iv.j * iv.sin(w) / w
            m[i, i], m[j, j] = a * iv.cos(w) + b * delta, a * iv.cos(w) - b * delta
            m[i, j], m[j, i] = b * g, b * g
        return m

    return layer([0, 2]) * layer([1]), 6 * g + 2 * sum(d)


def test_interval_and_scalar():
    for row in DATA["cases"].values():
        for sign, key in [(1, "positive"), (-1, "negative")]:
            trial = row[key]
            u = [sign * j for j in row["profile"]]
            f, tr = exact_rotation(u)
            shift = iv.mpf(str(trial["centered_shift"]))

            def characteristic(x):
                a = iv.matrix(f)
                for j in range(4):
                    a[j, j] -= iv.exp(-iv.j * x)
                y = det(a) * iv.exp(iv.j * (tr / 2 + 2 * x))
                assert abs(y.imag) < iv.mpf("1e-26")
                return y.real

            x = tr / 4 - 3 * iv.pi / 8 - shift
            h = iv.mpf("1e-9")
            assert abs(x) + h < iv.mpf("0.23")
            assert characteristic(x - h) * characteristic(x + h) < 0
            # An arbitrary common shift cancels in every terminal probability.
            for a in (f, f * iv.exp(-iv.j * shift)):
                v = iv.matrix([1, 0, 0, 0])
                for k in range(25):
                    if k <= 12 or k == 24:
                        p = trial["returns"][k] if k <= 12 else trial["return24"]
                        assert abs(abs(v[0]) ** 2 - p) < iv.mpf("1e-12")
                    v = a * v


def test_reflection():
    g, chi, _ = induced.calibration()
    _, base = induced.predict(np.zeros(3), g, chi)
    np.testing.assert_allclose(base[::-1, 1], -base[:, 1], atol=1e-12)
    for sign in [-1, 1]:
        _, w = induced.predict(sign * np.array([1, 0, -1]), g, chi)
        np.testing.assert_allclose(w[::-1, 0], w[:, 0], atol=1e-12)
        assert abs(np.vdot(w[:, 0], base[:, 1])) < 1e-12
