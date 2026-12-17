"""Exact public channels, hidden station control and held tilted comparisons."""

import json
from fractions import Fraction as F
from itertools import product
from math import exp

import numpy as np

from . import pairing as x


def test_public_joint_law_and_shuffled_station():
    nodes, _, masses = x.p.design()
    v = [[F(float(y)) for y in z] for z in nodes]
    weights = [
        m / k for m, k in zip(masses, (1, 24, 24, 8), strict=True) for _ in range(k)
    ]
    u = (F(3, 5), F(4, 5), F(0))
    # Product of two binary sign comparisons conditional on source signs.
    for f in x.p.settings()[0:6:2]:
        g, *w = f.normal
        a = f.gain
        k = sum(e * h for e, h in zip(w, u, strict=True))
        pol = [
            [
                a * (e + t * (1 + s * k / (1 + g)))
                for t, e in zip(w, [s * r for r in u], strict=True)
            ]
            for s in (-1, 1)
        ]
        vals = np.array(v, dtype=object) @ np.array(pol, dtype=object).T / 3
        # At rest both signs have equal success and, conditional on v, a
        # shared flip preserves the entire product law.
        if g == 1:
            assert np.array_equal(vals[:, 0] ** 2, vals[:, 1] ** 2)
            assert all(
                sum((1 + z * e) / 2 for e in row) == 1 for row in vals for z in (-1, 1)
            )
        # Average the raw comparisons for an independently chosen second sign.
        y = vals.mean(axis=1) ** 2
        ctrl = vals.mean(axis=1) * (np.array(weights) @ vals.mean(axis=1))
        assert all(t == 0 for t in ctrl)
        ref = np.array(weights) @ y
        if g == 1:
            assert ref == 0 and np.array_equal(y, ctrl)
        else:
            assert y[0] == 0 and ref * 54 / (a * a) == F(9, 16)
        # H sees only the label and fresh admission pilots. A random reference
        # keeps the mean active fraction fixed.
        assert sum(
            h * (F(1, 2) + (ref - t) / 4) for h, t in zip(weights, y, strict=True)
        ) == F(1, 2)


def test_rest_moment_and_public_pole():
    u = np.array([F(3, 5), F(4, 5), F(0)])
    v, _, m = x.p.design()
    w = [z / k for z, k in zip(m, (1, 24, 24, 8), strict=True) for _ in range(k)]
    for c in [1, 0, -1]:
        d = np.zeros((3, 3), dtype=object)
        for a, b in product((-1, 1), repeat=2):
            d += F(1 + c * a * b, 4) * np.outer(a * u, b * u)
        h = np.zeros((3, 3), dtype=object)
        one = np.zeros(3, dtype=object)
        for z, weight in zip(v, w, strict=True):
            z = np.array([F(float(t)) for t in z], dtype=object)
            slope = d.trace() / 6 - z @ d @ z
            h += weight * slope * np.outer(z, z)
            one += weight * slope * z
        assert (one == 0).all()
        assert np.array_equal(-24 * h - 8 * h.trace() * np.eye(3, dtype=int), d)
        assert F(1, 2) + d.trace() / 216 == F(108 + c, 216)


def test_off_axis_mixture_and_deficit():
    # Two different orthogonal pure rays can also share the same fair marginal.
    states = np.array([[1.0, 0, 0], [-1.0, 0, 0], [0, 1.0, 0], [0, -1.0, 0]])
    for other in (states, np.roll(states, 1, axis=0), 0.75 * states):
        D = (states.T @ other + other.T @ states) / 8
        diff = 1 - np.trace(D)
        assert (
            diff
            == np.mean(
                2
                - np.sum(states**2 + other**2, axis=1)
                + np.sum((states - other) ** 2, axis=1)
            )
            / 2
        )
        assert (diff == 0) == np.array_equal(states, other)


def test_replay():
    r = json.loads((x.HERE / "pairing.json").read_text())
    assert r == x.run()
    assert 32 * exp(-30) + 28 * exp(-29) < 2e-11
    for name, c in (("symmetrized_sharp", 1), ("independent", 0)):
        row = r[name]
        for key, val in (("rest", c), ("trace", 3 * (1 - c)), ("hidden_trace_D", c)):
            y, d = row[key]
            assert abs(y - val) < d < 0.4
        for y, d in row["hidden_one_sign"]:
            assert abs(y) < d
        for (y, d), k in zip(row["pressure"], [0.36, 0.64, 0], strict=True):
            assert abs(y - (1 - c + c * k)) < d


def test_native_pole_stress_by_quadratic_inversion():
    # Reconstruct the entire central tensor without evaluating the dyad formula.
    _, checks = x.settings()
    decoder, held = x.p.decoder()
    for name, c in (("shared", 1), ("independent", 0), ("opposite", -1)):
        y = np.array([float(F(t)) for _, t in checks[name]])
        entries = decoder @ y[:10]
        q = np.zeros((4, 4))
        for z, (i, j) in zip(entries, x.p.interval.MONOMIALS, strict=True):
            q[i, j] = q[j, i] = z
        expected = np.diag([c, 1 - c, 1 - c, 1 - c]).astype(float)
        u = np.array([0, 0.6, 0.8, 0])
        expected += c * np.outer(u, u)
        np.testing.assert_allclose(q, expected, atol=1e-12)
        assert abs(held @ entries - y[-1]) < 1e-12


def test_observed_symmetry_both_input_columns():
    cfg = x.p.settings()
    columns = list(map(x.signals, cfg[:7]))
    flip = np.array([1, -1, -1, -1])
    assert np.array_equal(columns[0][0] * flip, columns[0][1])
    for j in (1, 3, 5):
        assert cfg[j].gain == cfg[j + 1].gain
        assert np.array_equal(columns[j][::-1] * flip, columns[j + 1])
        # Pair with the same private sign, retaining the calibrated gain.
        shared = x.scores(columns[j], 1)[1]
        sharp = [columns[i][0, 1:] for i in (j, j + 1)]
        assert np.array_equal(shared, sum(np.outer(b, b) for b in sharp) / 2)
