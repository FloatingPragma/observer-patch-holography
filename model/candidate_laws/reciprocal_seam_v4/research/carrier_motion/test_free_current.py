"""Check both independent receiver records without the field simulator.

Multiply the short dyadic paths exactly. Compare the interval test of
the long orbit against a different diagonalization and a finite difference.
"""

import json
from copy import deepcopy
from itertools import product

import numpy as np
import pytest
import sympy as sy
from scipy.optimize._numdiff import approx_derivative

from . import free_motion as test
from . import free_reading as f
from . import free_recurrence as a
from . import joined_range as r
from . import ruler_source
from .registration import digest
from .test_focus_range import LAYERS, gate
from .test_motion import same, saved

B, C, D = 1, 2, 3
AMP = gate(1, 16)[C, B]


def contribution(t):
    return gate(1, t)[:, B] * gate(t, 16)[C]


def test_exact_centres_and_minimality():
    # All the components of 185*w are integers. Check before division.
    assert (AMP * AMP.conjugate()).real == 185 / 512
    z = np.array([contribution(k) for k in f.CUTS])
    assert np.array_equal(z.sum(axis=1), np.full(4, AMP))
    w = 512 * (z * AMP.conjugate()).real
    assert np.array_equal(
        w,
        np.array(
            [
                [0, 185, 0, 0, 0, 0, 0, 0, 0],
                [92, 49, -16, 0, 0, 60, 0, 0, 0],
                [22, 55, 51, 3, 0, 54, 0, 0, 0],
                [0, 0, 185, 0, 0, 0, 0, 0, 0],
            ]
        ),
    )
    u = sy.Matrix((w @ a.survey()).astype(int))
    assert u == sy.Matrix([[0, 0, 0], [92, -16, 60], [19, 54, 54], [0, 185, 0]])
    assert u[1:, :].det() / 185**3 == sy.Rational(-3828, 34225)
    for i in range(4):
        remaining = np.delete(np.array(u, dtype=float), i, axis=0)
        assert np.linalg.matrix_rank(np.diff(remaining, axis=0)) == 2


def check(count, expected):
    assert abs(f.mean(count) - expected).max() < f.EPS


def test_directed_contrasts_and_gains():
    data = saved("free_currents")
    source = ruler_source.read()
    assert source["manifest_sha256"] == data["manifest_sha256"]
    assert data["registration_sha256"] == digest(ruler_source.FILE)
    assert list(data["holders"].values()) == source["names"]
    for l, scale in zip("CD", (1, 0.5), strict=True):
        rec = data["receivers"][l]
        check(rec["idle"], 185 * scale / 512)
        _, flow, weights = f.currents(rec)
        for j, (t, edge, s_plus, s_minus) in enumerate(rec["visits"]):
            p, q = map(r.NAMES.index, edge)
            assert edge in LAYERS[t % 5]
            before, after = contribution(t), contribution(t + 1)
            gain = after[q] - before[q]
            assert gain == before[p] - after[p]
            assert abs((gain / AMP).real - flow[j]) < f.ERR
            u = gate(1, t)[:, B]
            v = gate(t + 1, 16)[C]
            forward = (1 + 1j) * v[q] * u[p] / 2
            reverse = (1 + 1j) * v[p] * u[q] / 2
            assert forward - reverse == gain
            for h, k in [(1, s_plus), (-1, s_minus)]:
                out = AMP + (h * 1j - 1) * forward + (-h * 1j - 1) * reverse
                check(k, scale * (AMP.conjugate() * out).imag)
        assert (
            np.max(
                abs(weights - (np.stack([contribution(t) for t in f.CUTS]) / AMP).real)
            )
            < 24 * f.ERR
        )


def test_prediction_and_new_samples():
    a0 = saved("free_forecast")
    same(f.make(), a0)
    report = test.make()
    same(report, saved("free_report"))
    assert report["trial_failure_bound"] < 6e-20
    new = saved("free_checks")
    d = f.src.matrix()
    w = np.array([(contribution(t) / AMP).real for t in f.CUTS])
    for l, g in [("C", 185 / 512), ("D", 185 / 1024)]:
        raw = new["receivers"][l]
        check(raw["idle"], g)
        check(raw["site"], g * w)
        check(raw["station"], g * (1 - w @ d / 8))
        assert report["comparisons"][l]["max_position_error"] < 9e-6
    expected = (185 / 512) * (185 / 1024) * (1 - w @ d @ w.T / 8) / 9
    check(new["pairs"], np.array([expected[i, j] for i, j in f.PAIRS]))
    delta = np.diff(np.eye(4), axis=0)
    actual = -delta @ (w @ d @ w.T) @ delta.T / 2
    obs = report["pair_only"]
    assert (
        np.linalg.norm(np.array(obs["step_gram"]) - actual, 2) < obs["operator_error"]
    )
    # Under the changed interpretation the C weight at the last cut is 64/89.
    z = gate(16, 17)[D] * gate(1, 16)[:, B]
    control = new["unfiltered_D"]
    check(control["idle"], (z.sum().conjugate() * z.sum()).real)
    check(control["C_at_16"], (z.sum().conjugate() * z[C]).real)
    assert abs((z[C] / z.sum()).real - 64 / 89) < 1e-13


def test_robustness_and_negative_controls():
    counts = deepcopy(saved("free_currents")["receivers"]["C"])
    counts["visits"].pop()
    with pytest.raises(AssertionError):
        f.currents(counts)
    # Permuting the two signs across an active visit loses the terminal result.
    counts = deepcopy(saved("free_currents")["receivers"]["D"])
    t, e, p, q = counts["visits"][0]
    counts["visits"][0] = [t, e, q, p]
    with pytest.raises(AssertionError):
        f.currents(counts)
    raw = saved("free_checks")
    # Destroy every pair comparison, preserving all station and clock signs.
    flat = [f.N // 2 for _ in f.PAIRS]
    g, h = [f.mean(raw["receivers"][l]["idle"]) for l in "CD"]
    with pytest.raises(AssertionError):
        test.paired(flat, g, h)
    assert (
        np.linalg.norm(np.diff(np.array(saved("free_report")["pair_only"]["offsets"])))
        > 0.8
    )


def test_recurrence_and_box():
    assert saved("free_neighbourhood") == json.loads(json.dumps(a.make()))
    F = gate(1, 6)
    assert np.array_equal(F, np.array(a.period(), complex))
    roots, V = np.linalg.eig(F)
    sextic = np.where(
        (abs(roots**2 + 1.5j * roots - 1) > 0.001) & (abs(roots - 1) > 0.001)
    )[0]
    quadratic = np.where(abs(roots**2 + 1.5j * roots - 1) < 0.001)[0]
    idx = [
        *sorted(sextic, key=lambda j: np.angle(roots[j])),
        *sorted(quadratic, key=lambda j: np.angle(roots[j])),
        np.argmin(abs(roots - 1)),
    ]
    V = V[:, idx]

    def wave(t):
        return (V * np.exp(1j * np.r_[t[:5], -sum(t[:5]), t[5], -t[5], 0])) @ V.conj().T

    def moments(u, v):
        w = np.array(
            [
                (np.linalg.matrix_power(F, k) @ u)
                * (v @ np.linalg.matrix_power(F, 2 - k))
                for k in range(3)
            ]
        )
        assert abs(w[0].sum()) ** 2 > 0.12
        w = (w / w.sum(axis=1)[:, None]).real
        # Use the measured pair table to compute b, independently of the derivatives.
        return np.c_[w @ a.survey(), np.diag(w @ f.src.matrix() @ w.T) / 2]

    def value(t):
        return moments(wave(t[:6])[:, B], wave(t[6:])[C]).ravel()

    t = np.array(a.CENTRE) / 1e15
    expected = np.c_[
        np.array([np.array(a.START) + j * np.array(a.STEP) for j in range(3)]) / 1e9,
        np.zeros(3),
    ]
    assert max(abs(value(t) - expected.ravel())) < 1e-12
    j = approx_derivative(value, t, abs_step=1e-6)
    inv = np.linalg.inv(j)
    assert 45 < np.linalg.norm(inv, np.inf) < 46
    for signs in product((-1, 1), repeat=2):
        trial = t + np.repeat(signs, 6) * 1e-6
        assert (
            np.linalg.norm(
                np.eye(12) - inv @ approx_derivative(value, trial, abs_step=1e-6),
                np.inf,
            )
            < 0.5
        )
    check_values = moments(
        np.linalg.matrix_power(F, 302)[:, B], np.linalg.matrix_power(F, 86)[C]
    )
    assert np.array_equal(
        np.rint(check_values * 1e6),
        saved("free_neighbourhood")["finite_example"]["position_offset_millionths"],
    )
