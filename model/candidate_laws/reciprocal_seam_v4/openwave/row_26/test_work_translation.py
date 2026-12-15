"""Test the source, inferred motion and phase against independent readings."""

import json
import numpy as np
import pytest
import sympy as sp
from . import work_translation as t, six_radii as six
from .test_work_shift import operators


def close(x, y):
    np.testing.assert_allclose(x, y, atol=3e-12, rtol=0)


def test_charges_and_native_projection():
    # Both slots of the second-order action, with the native first step held.
    for length in [6, 8, 10]:
        shift, f, q, m = operators(length)
        a = sp.eye(length).extract(
            [j + (-1) ** j for j in range(length)], range(length)
        )
        b = sp.eye(length).extract(
            [(j - (-1) ** j) % length for j in range(length)], range(length)
        )
        unit = sp.eye(length)
        d = (shift - shift.T) / 2 - (shift**2 - shift.T**2) / 4
        assert sp.im(m) == -2 * d
        for old, other in [(a, b), (b, a)]:
            x = (old - sp.I * unit) / sp.sqrt(2)
            y = (other - sp.I * unit) / sp.sqrt(2)
            phase = (1 + sp.I) / sp.sqrt(2)
            time = (
                phase * x - phase.conjugate() * y.H,
                phase * y * x - phase.conjugate() * unit,
            )
            space = (d, d * x)

            def symplectic(w):
                return (sp.sqrt(2) * (w[1] - x.H * w[0])).expand()

            for w, expected in [(space, m), (time, -q)]:
                if old == b:
                    expected = (shift * expected * shift.T).expand()
                assert symplectic(w) == expected
                # Projection removes an orthogonal wave and obeys the native update.
                p = sp.I * expected / 2
                assert symplectic((w[0] - p, w[1] - x * p)).is_zero_matrix
            if old == a:
                assert (y * x + sp.I * f).expand().is_zero_matrix
                for op in (q, m):
                    assert (x * op * x.H - shift * op * shift.T).expand().is_zero_matrix


def test_velocity_and_occupation():
    # Algebraic from the two matching permutations, including both signs.
    c, s = sp.symbols("c s", real=True)
    x, y, z = [
        sp.Matrix(v)
        for v in ([[0, 1], [1, 0]], [[0, -sp.I], [sp.I, 0]], [[1, 0], [0, -1]])
    ]
    eye = sp.eye(2)
    a, b = c * z + s * y, c * z - s * y
    h = z + s * x

    def reduced(matrix):
        return matrix.applyfunc(
            lambda term: sp.rem(term.expand(), c**2 + s**2 - 1, c).expand()
        )

    def same(left, right):
        assert reduced(left - right).is_zero_matrix

    f = (b - sp.I * eye) * (a - sp.I * eye) * sp.I / 2
    same(f, c * h - sp.I * s**2 * eye)
    q = 2 * eye - (1 - sp.I) * f - (1 + sp.I) * f.H
    d = sp.I * s * (z - c * eye)
    m = d * a - a * d - 2 * sp.I * d
    same(m, 2 * s * (h - c * eye))
    same(m * (1 + s * s), q * s * h)
    same(m * m + 4 * (eye - f.H) * (eye - f), q * q)
    same(h * h, (1 + s * s) * eye)


def test_three_local_rates_predict_all():
    stored = json.loads(t.OUT.read_bytes())
    replay = t.report()
    assert stored["impulse_sha256"] == replay["impulse_sha256"]
    assert stored["chart"] == replay["chart"]
    assert len(stored["trials"]) == 12
    for old, r in zip(stored["trials"], replay["trials"], strict=True):
        for kind in ["raw", "prediction", "measured"]:
            for name, value in old[kind].items():
                close(value, r[kind][name])
        a = r["prediction"]
        for name, value in r["measured"].items():
            close(a[name], value)
        k, b = r["pitch"], r["branch"]
        c, s = np.cos(k), np.sin(k)
        d = np.sqrt(1 + s * s)
        u = t.launch(k, b)
        profile = six.scores(np.outer(u, u.conj()), 0)[0]
        close(3 * (profile[3] + profile[2]), a["q"])
        close(3 * (profile[3] - profile[2]), a["m"])
        close(a["velocity"], b * s / d)
        close(a["pressure"], a["q"] * (s / d) ** 2)
        close(a["weight"], 2 * (d - b * c))
        close(a["step"], [b * c * d, -s * s])
        close(a["cell"], [np.cos(2 * k), np.sin(2 * k)])
    mix = replay["mixture"]
    for name in mix["prediction"]:
        close(mix["prediction"][name], stored["mixture"]["prediction"][name])
    for name in ["mean_velocity", "mean_pressure", "mean_return"]:
        close(mix[name], stored["mixture"][name])
    assert abs(mix["mean_velocity"]) < 1e-12
    assert mix["mean_pressure"] - mix["prediction"]["pressure"] > 0.11
    assert abs(mix["mean_return"][1] - mix["prediction"]["step"][1]) > 0.24
    with pytest.raises(ValueError):
        t.infer([0.0, 0.0, 0.0])


def test_same_normalized_energy_different_phase():
    trials = json.loads(t.OUT.read_bytes())["trials"]
    ratios = []
    for j in range(0, 12, 4):
        a, b = [trials[k] for k in [j, j + 3]]
        v, w = a["prediction"], b["prediction"]
        close(v["q"] / v["weight"], w["q"] / w["weight"])
        close(v["m"] / v["weight"], w["m"] / w["weight"])
        f, h = (complex(*arm["measured"]["step"]) for arm in [a, b])
        ratios.append(f * h.conjugate())
    close(
        ratios,
        [
            (-7 + 1j * np.sqrt(15)) / 8,
            (-1 + 1j * np.sqrt(3)) / 2,
            (1 + 3j * np.sqrt(7)) / 8,
        ],
    )
    assert abs(ratios[-1] - ratios[0]) > 1


def test_preparation_must_select_a_single_mode():
    # A held-out two-step signal at the boundary need not have the cell value.
    u = t.launch(np.pi / 6, 1)
    v = six.A @ six.B @ u
    assert abs(3 * np.vdot(u[:2], v[:2]) - 3 * np.vdot(u[2:4], v[2:4])) > 0.05
