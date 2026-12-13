"""Direct pulse reconstruction, resolvable departures and independent dual checks."""

import json
from fractions import Fraction as F
from math import exp, sin, pi
from pathlib import Path

import numpy as np
import pytest
import sympy as sp

from ...runner import check
from ..joint_field import histories, first
from . import reach, contact


def saved(m):
    return json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


@pytest.mark.parametrize("module", [reach, contact])
def test_replay(module):
    check(module.read(), saved(module))


def test_duals_from_responses():
    # Source for G here is the calibrated response bank rather than incidence.
    data = saved(reach)
    impulses = json.loads(
        (Path(__file__).parents[2] / "research/observer_clock/action.json").read_text()
    )
    assert data["seams"] == impulses["oriented_seams"]
    y = sp.zeros(105, 26)
    for j, col in enumerate(impulses["response_columns"]):
        for i, z in col:
            y[i, j] = sp.Rational(z)
    k = y * y[impulses["train"], :].inv() * y.T
    g = k - k * k / 4
    assert len(data["tests"]) == 105 and data["certified"] == 101
    for i, trial in enumerate(data["tests"]):
        assert trial["edge"] == data["seams"][i]
        if not trial["proved"]:
            assert k[i, i] == 0
            continue

        def vector(size, key):
            z = sp.zeros(size, 1)
            for j, v in trial[key]:
                z[j] = sp.Rational(v)
            return z

        b = vector(105, "beta")
        d = g * b
        assert d[i] == 1
        # Propagate gradients without constructing a cycle basis.
        rows = [
            j
            for j, pair in enumerate(data["seams"])
            if k[j, i] != 0 or set(pair) & set(trial["edge"])
        ]
        potential = {trial["edge"][0]: 0}
        for _ in rows:
            for j in rows:
                u, v = data["seams"][j]
                if u in potential:
                    potential.setdefault(v, potential[u] - d[j])
                elif v in potential:
                    potential[u] = potential[v] + d[j]
        for j in rows:
            u, v = data["seams"][j]
            assert b[j] == 0 and d[j] == potential[u] - potential[v]
        if i == data["launch"]:
            q = dict(zip(data["owners"], vector(80, "potential"), strict=True))
            gamma = vector(105, "gamma")
            for j, (u, v) in enumerate(data["seams"]):
                assert d[j] == q[u] - q[v] + gamma[j]
                if j in rows:
                    assert gamma[j] == 0
            assert 5 * sum(map(abs, b)) + sum(map(abs, gamma)) == F(data["weight"])


def test_clock_algebra():
    # Use full matrices, check every source and every remote row.
    c, _, k, g = reach.matrices()
    eye = sp.eye(k.rows)
    a = (-k / 2).row_join(eye).col_join((-k).row_join(k / 2))
    m = (eye - k).row_join(eye).col_join((-k).row_join(eye))
    assert a * a == sp.diag(-g, -g)
    assert a * m == m * a
    outer = (-m * a)[:105, :105] - 2 * g
    assert outer == -k / 2 and len(c.seams) == 105


def test_pulses():
    r = saved(contact)
    c, *_ = reach.matrices()
    k = first.bank(c)
    i = c.index[10, 11]
    var = first.gaussian(k)[i, i]
    _, base, _, _ = first.prepare(c)
    beta = k[i] @ base
    chi = 1 / 108
    for trial in r["pulses"]:
        p = trial["fraction"]
        assert abs(trial["mixed"] - chi * 9 * k[i, i] * p * (2 * p - 1) / 4) < 1e-13
        field = 0.5 * chi * (9 - 3 * p * beta - 9 * k[i, i] * p * (1 - p))
        sign = exp(-0.5 * ((1 - p) / 18) ** 2 * var) * sin((1 - p) / 12)
        assert abs(trial["residual"][0] - field + pi / 4 * sign) < 1e-12
    assert abs(r["pulses"][2]["residual"][0]) > 0.004
    assert abs(r["changes_at_switch"][0][0]) > 0.005


def test_repeated_echo():
    # Direct two-branch coherence from the response bank on a fixed link.
    r = saved(contact)
    for n, report in enumerate(r["echo"], 1):
        gram, means = histories.kernel(n)
        h = gram[:-1:2, :-1:2]
        var = h.real.sum() / 18**2
        phase = np.triu(h.imag, 1).sum() / 18**2 - (1 / 12 + means[::2] / 18).sum()
        amplitude = np.exp(-var / 2 + 1j * phase)
        assert abs(report["locations"][0][1] - (1 - amplitude.real) / 2) < 1e-12
        assert abs(report["locations"][4][1] - 0.5) < 1e-12
        assert abs(report["home"][4] - r["held"][n - 1]["home"][1]) < 1e-12
        assert abs(report["home"][5]) < 1e-12
