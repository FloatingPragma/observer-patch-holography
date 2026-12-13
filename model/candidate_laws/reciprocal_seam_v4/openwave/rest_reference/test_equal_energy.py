"""Exact equalities and native seven-count propagation on separated windows."""

import json
from pathlib import Path

import numpy as np
import sympy as sp

from ...runner import check
from . import equal_energy as e

SAVED = json.loads(Path(e.__file__).with_suffix(".json").read_bytes())


def test_exact_totals():
    c, y = sp.Rational(1, 8), sp.Rational(29, 63)
    # Squared energies, using cos(2a ± 2x).
    assert 6 - 2 * c == sp.Rational(23, 4)
    for sign in (1, -1):
        energy = (sp.sqrt(23) + sign * sp.sqrt(sp.Rational(34, 63))) / 2
        cos2 = c * y - sign * sp.sqrt((1 - c**2) * (1 - y**2))
        assert sp.simplify(energy**2 - 6 + 2 * cos2) == 0
    assert 8 * (1 - c) == 7
    assert 8 * (1 - c) * (1 + y) / 2 == sp.Rational(46, 9)
    check(e.read(), SAVED)
    assert SAVED["phase_difference"] > 2 * SAVED["phase_error"]
    for name, sign in [("upper", -1), ("lower", 1)]:
        data = SAVED[name]
        assert sign * data["signal"]["relative_phase"] > 0.2724
        assert abs(data["control"]["relative_phase"]) < 1e-13
        left, right = data["totals"]
        assert abs(left["P"] - np.sqrt(7)) < 1e-13
        assert abs(right["P"] - np.sqrt(46) / 3) < 1e-13
        assert abs(left["K"] - right["K"]) < 1e-13


def test_native_coincidences():
    # Independent ordered-mode formula. Three columns per window. Their
    # supports remain disjoint, so the two-upper evolution factors exactly.
    inertia = e.pair.gap.inertia
    doc = json.loads((e.pair.gap.guide.HERE / "guide.json").read_bytes())
    priorities = doc["priorities"]
    prefix, parity = inertia.align(priorities)
    assert len(prefix) == 40 and parity == 0
    layers = [[] for _ in range(7)]
    free = [0] * 2049
    for j in sorted(range(2048), key=priorities.__getitem__):
        t = max(free[j : j + 2])
        layers[t].append(j)
        free[j] = free[j + 1] = t + 1
    a, b = SAVED["starts"]
    assert b - a - 4 > 2 * (2 * len(prefix) + len(layers))
    for high, key in [(True, "upper"), (False, "lower")]:
        initial = np.zeros((2049, 6), complex)
        for i, p in enumerate(SAVED["p"]):
            t = inertia.parameter(1, p, high)
            x = np.array([inertia.study.amplitude((k,), t) for k in range(5)])
            initial[a : a + 5, i] = initial[b : b + 5, i + 3] = x / np.linalg.norm(x)
        end = initial.copy()
        for n, group in enumerate(prefix[::-1] + layers + prefix):
            ix = np.array(group)
            r = (1 + (-1j if n < len(prefix) else 1j)) / 2
            delta = r * (end[ix] - end[ix + 1])
            end[ix] -= delta
            end[ix + 1] += delta
        assert not np.any(end[:1000, 3:]) and not np.any(end[1000:, :3])
        for label, ids in [("signal", [(0, 3), (1, 5)]), ("control", [(1, 5), (2, 4)])]:
            baseline, changed = [
                np.outer(initial[a : a + 5, j], initial[b : b + 5, k]) for j, k in ids
            ]
            z = np.array([1, -1, 1j, -1j])
            start = baseline + z[:, None, None] * changed
            weight = (abs(start) ** 2).sum((1, 2))
            out, other = [end[a + 2, j] * end[b + 2, k] for j, k in ids]
            rates = (
                abs(np.stack([start[:, 2, 2], start[:, 4, 4], out + z * other])) ** 2
                / weight
            )
            record = SAVED[key][label]
            np.testing.assert_allclose(
                weight, record["norm_squared"], atol=1e-13, rtol=0
            )
            np.testing.assert_allclose(rates, record["rates"], atol=1e-13, rtol=0)
            # Explicit orthogonal arms must not use the coherent launch weights.
            marked = record["marked"]
            assert marked["norm_squared"] == 2 and marked["beat"] is None
            slots = [
                [baseline[2, 2], changed[2, 2]],
                [baseline[4, 4], changed[4, 4]],
                [out, other],
            ]
            p = (
                abs(np.array(slots)[:, None, :] * np.column_stack((np.ones(4), z))) ** 2
            ).sum(2) / 2
            np.testing.assert_allclose(
                p.T, [marked["rates_per_setting"]] * 4, atol=1e-13, rtol=0
            )
            assert np.max(abs((p * 2) @ z.conj() / 4)) < 1e-14
