"""Independent turn, phase, control and adaptive record tests."""

from math import pi

import json
import numpy as np
from scipy.linalg import expm

from . import guide_control as g
from . import turn_phase as t
from . import turn_powers as p


def test_finite_power_rule():
    w = np.array([0, 1, -1, -1, 1, 0]) / 2
    y = np.array([1, 0, -1, -1, 0, 1]) / 2
    basis = np.stack([w, (2 * y - w) / np.sqrt(3)], axis=1)
    h = basis.T @ t.run(4, 2, t.block()[1], basis)
    axis = (h - np.eye(2) / 16384) / (1j * np.sqrt(1 - 16384.0**-2))
    np.testing.assert_allclose(axis[0, 0], p.Z, atol=2e-14, rtol=0)
    np.testing.assert_allclose(axis @ axis, np.eye(2), atol=2e-14, rtol=0)
    mirror = basis.T @ t.run(4, 2, [0, 0], basis)
    assert p.angles()[2] < p.LIMIT
    profiles = g.f.smears(g.N)
    phases = np.r_[
        np.linspace(-pi, pi, 101), profiles.ravel(), profiles.sum(axis=0), pi / 4
    ]
    for phi in phases:
        k, j, k2 = p.counts(phi)
        assert k == k2 and 0 <= k < p.Q and 0 <= j < p.Q
        x = p.rotation(axis, p.actual_angle(k))
        y = p.rotation(axis, p.actual_angle(j))
        state = x @ mirror @ y @ mirror @ x
        assert (
            np.linalg.norm(state - np.diag(np.exp([1j * phi, -1j * phi])), 2) < 3.12e-12
        )


def test_linear_choice():
    for theta in (0, -2.2, 0.87, pi):
        ideal = np.eye(8, dtype=complex)
        ideal[-1, -1] = np.exp(1j * theta)
        np.testing.assert_allclose(g.triple(theta), ideal, rtol=0, atol=2e-15)


def test_pulse_before_compression():
    v = g.returns(2)
    f = g.f.smears(2)[0]
    # Direct chronological action on full pair amplitudes and the blank.
    rng = np.random.default_rng(4)
    x = rng.normal(size=len(v) + 1) + 1j * rng.normal(size=len(v) + 1)
    y = x.copy()
    for j, angle in enumerate(f):
        z = y[0]
        overlap = np.vdot(v[:, j], y[1:])
        a, b = expm(1j * angle * np.array([[0, 1], [1, 0]])) @ np.array([z, overlap])
        y[0] = a
        y[1:] += (b - overlap) * v[:, j]
    q, r = np.linalg.qr(v)

    def compress(a):
        return np.r_[a[0], q.conj().T @ a[1:]]

    np.testing.assert_allclose(
        g.pulse(r, f) @ compress(x), compress(y), atol=1e-14, rtol=0
    )


def test_closed_path_loses_the_source():
    rows = json.loads(g.OUT.read_text())["source_control"]
    for row in rows:
        live = g.source_control(g.N, row["copies"])
        for k in ("closed", "single"):
            np.testing.assert_allclose(live[k], row[k], atol=1e-11, rtol=0)
    blank, driven = rows[1]["closed"]
    assert driven - blank > 0.015
    blank, driven = rows[-1]["closed"]
    assert 0 < driven - blank < 0.00014
    c = g.f.measured(g.N, g.f.s.ordered(g.f.s.apparatus(2 * g.N)))
    phase = 2 * c[0, 1].imag
    assert abs(blank - (1 + np.cos(phase)) / 2) < 0.0003
    resolvable = np.exp(-c[0, 0].real / 2) * (1 - np.cos(phase)) / 2
    x, y = rows[-1]["single"]
    assert x - y > 0.081 and abs((x - y) - resolvable) < 0.0001


def test_held_four_results():
    old = json.loads(g.OUT.read_text())
    row = g.report()
    for d in (old, row):
        assert d["agreement"] < 1e-12 and d["changed"] > 0.28
        seq = d["forward"]["rounds"]
        assert seq[0]["tv"] > 0.09 and seq[-1]["tv"] < 7.53e-6
        assert all(abs(sum(y["probabilities"]) - 1) < 1e-12 for y in seq)
        assert d["pulse_budget"]["additional_tv"] < 7.67e-7
        assert seq[-1]["tv"] + d["pulse_budget"]["additional_tv"] < 8.3e-6
    assert old["pulse_budget"] == row["pulse_budget"]
    for x, y in zip(old["forward"]["rounds"], row["forward"]["rounds"], strict=True):
        np.testing.assert_allclose(
            x["probabilities"], y["probabilities"], atol=1e-12, rtol=0
        )
    np.testing.assert_allclose(
        abs(g.returns(g.N)), abs(g.returns(g.N, True)), atol=0, rtol=0
    )
