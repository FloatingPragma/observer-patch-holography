"""Independent checks of the field, the switched action and terminal costs."""

import json
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import step as s


RUN = json.loads(Path(s.__file__).with_suffix(".json").read_bytes())


def test_deposit():
    check(s.read(), RUN)


def test_writes_and_prices():
    sites = np.asarray(RUN["holders"])
    assert len(RUN["held"]) == 68
    assert RUN["bypass"][:: len(RUN["bypass"]) - 1] == [4925, 4927]
    for u in s.OFFSETS:
        # First close every vertex except for the mobile part.
        residual = np.zeros(5120, int)
        residual[sites] = -1
        for j, label in RUN["held"]:
            residual[j] -= {1: 1, 5: -3}[label]
        for a, b, amount in RUN["fixed"]:
            residual[a] += amount
            residual[b] -= amount
        for a, b in pairwise(RUN["bypass"]):
            residual[a] += u
            residual[b] -= u
        assert not np.any(np.delete(residual, sites))
        for x in range(200):
            readings = residual[sites]
            readings[x] += 4
            flow = -np.cumsum(readings)
            assert flow[-1] == 0
            expected = np.full(199, -2)
            expected[:x] += 4
            expected[99] += u
            np.testing.assert_array_equal(flow[:-1], expected)
            assert flow @ flow - (198 * 4 + (u - 2) ** 2) == 8 * u * (x >= 100)


@pytest.mark.parametrize("u", [1, 16, 34])
def test_dense_action_and_work(u):
    # Derive every switch jump from its two generator matrices.
    e = np.eye(200)
    h = []
    whole = e.copy()
    for group in RUN["layers"]:
        d = e[group] - e[np.array(group) + 1]
        ht = np.pi / 4 * d.T @ d + (2 * u / 27) * np.diag(np.arange(200) >= 100)
        h.append(ht)
        whole = expm(-1j * ht) @ whole
    v = s.launch(RUN["layers"], 1.1, s.G)
    work = 0.0
    pulses = [expm(-1j * op) for op in h]
    first = v.copy()
    trial = next(t for t in RUN["trials"] if t["phase"] == 1.1 and t["offset"] == u)
    for t in range(400):
        v = pulses[t % 5] @ v
        work += np.vdot(v, (h[(t + 1) % 5] - h[t % 5]) @ v).real
        if t + 1 in (200, 400):
            report = trial["stops"][(t + 1) // 200 - 1]
            np.testing.assert_allclose(
                v, np.linalg.matrix_power(whole, (t + 1) // 5) @ first, atol=1e-12
            )
            np.testing.assert_allclose(
                abs(v) ** 2, report["readings"]["locations"], atol=1e-12
            )
            assert abs(work - report["net_switch_input"]) < 1e-11


def test_support_and_angle_bounds():
    w, c = s.series(18)
    assert abs(w).sum() < 3.496 and 1.56e-6 < c * 2**-17 < 1.562e-6
    layers = RUN["layers"]
    cone = s.cone(layers, 18)
    for u in (-1, 3, 34):
        f = 2 * u / 27
        op = s.sweep(layers, f, s.G)
        base = s.sweep(layers, f, s.G, cut=True)
        cur = np.eye(s.N)
        ref = np.eye(s.N)
        for n in range(18):
            cur, ref = op @ cur, base @ ref
            diff = cur - ref
            assert np.max(abs(diff[:, ~cone[0, n]])) < 1e-13
            assert np.max(abs(diff[~cone[1, n]])) < 1e-13
        b = abs(np.angle(np.exp(5j * f)))
        x = np.linspace(-(np.pi + b) / 2, (np.pi + b) / 2, 4001)
        approx = np.sin(np.outer(x, np.arange(1, 19))) @ w
        rho = (1 + np.sin(b / 2)) / 2
        assert np.max(abs(x - approx)) <= c * rho**18 / (1 - rho)


def test_terminal_only():
    w, _ = s.series(18)
    cones = s.cone(RUN["layers"], 18)
    for trial in RUN["trials"]:
        for rep in trial["stops"]:
            budget = 2 * rep["bound"]["angle_error"]
            delta = 0
            for sign, obs in [(-1, trial["initial"]), (1, rep["readings"])]:
                p = np.array(obs["locations"])
                assert abs(p.sum() - 1) < 1e-11
                budget += 2 * abs(w) @ np.sqrt((cones[0] @ p) * (cones[1] @ p))
                delta += sign * (
                    s.means(obs).sum() + p[100:].sum() * trial["principal_step"]
                )
            assert abs(budget - rep["bound"]["total"]) < 1e-11
            assert abs(delta) <= budget + 3.13e-6
    sample = {t["offset"]: t["stops"] for t in RUN["trials"] if t["phase"] == 1.1}
    assert abs(sample[1][0]["mismatch"]) > 0.02
    assert sample[1][1]["bound"]["total"] < 0.0001
    assert abs(sample[1][1]["mismatch"]) < 2e-8
    assert sample[-1][1]["electric_gain"] < 0
    assert sample[16][1]["inferred_gain"] > 0.35
    assert sample[34][1]["mismatch"] > 10
