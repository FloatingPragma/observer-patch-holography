"""Exact current identities, local sign reconstruction, and out-of-family controls."""

import json
from math import pi, sqrt

import numpy as np
import pytest
import sympy as sp

from . import single_stop as s

SAVED = json.loads(s.OUT.read_text())


def test_cell_identities():
    z = sp.symbols("z", nonzero=True)
    a, c = (1 - sp.I) / 2, (1 + sp.I) / 2
    even = sp.Matrix([[a, c], [c, a]])
    odd = sp.Matrix([[a, c / z], [c * z, a]])
    f = odd * even

    def star(x):
        return x.subs(sp.I, -sp.I).T.subs(z, 1 / z)

    def X(x):
        return -z * x.applyfunc(sp.expand).diff(z)

    def zero(x):
        assert x.applyfunc(sp.expand) == sp.zeros(*x.shape)

    q0 = sp.Matrix([[0, 1 - 1 / z], [z - 1, 0]]) * star(odd) / a
    q = ((q0 + star(q0)) / 2).applyfunc(sp.expand)
    identity = sp.eye(2)
    S = ((f - star(f)) / (2 * sp.I)).applyfunc(sp.expand)
    R = ((f + star(f)) / 2).applyfunc(sp.expand)
    P = sp.Matrix([[1, sp.I], [-sp.I, -1]]) / 2
    K = (4 * S * R).applyfunc(sp.expand)
    x = sp.symbols("x0:6")
    # A vector and two arbitrary derivatives at z.
    u = sp.Matrix([x[0] + x[1] * z + x[2] * z * z, x[3] + x[4] * z + x[5] * z * z])

    def L(w):
        return (X(q * w) + q * X(w)) / 2

    def D(w):
        return X((S - identity) * X(w)) + P * X(w)

    def T(w):
        return L(R * w) + R * L(w)

    def V(w):
        return 2 * (D(R * w) + R * D(w)) - (K - S) * w

    zero(star(f) * f - identity)
    zero(star(f) * K * f - K)
    zero(star(f) * L(f * u) - L(u) - 2 * S * u)
    zero(star(f) * D(f * u) - D(u) - L(u) - S * u)
    zero(V(sp.Matrix([1, 1])))
    zero(star(f) * V(f * u) - V(u) - 2 * T(u) - K * u)


def test_projected_lags_and_moments_on_every_column():
    # Each column is a single power prepared by evolving the two separate seeds.
    stop = 360
    grid = np.arange(318, 403)
    data = np.stack([s.d.evolution(stop)[i] for i in grid], axis=1)
    e, d = data[:, :, 0], data[:, :, 1]
    G = d.conj().T @ d
    K, T, V = [((e.conj().T @ matrix @ e) * G).real for matrix in s.forms(s.d.SIZE)]
    j = grid[:, None] - stop
    target = (
        -np.eye(len(grid)) / 2
        + np.eye(len(grid), k=2) / 4
        + np.eye(len(grid), k=-2) / 4
    )
    for actual, desired in (
        (K, target),
        (T, -(j + j.T) * target / 2),
        (V, j * j.T * target),
    ):
        np.testing.assert_allclose(actual, desired, atol=5e-12, rtol=0)
    # All moment matrices from independent centred differences, including guard bins.
    stamps = np.arange(grid[0] - 1, grid[-1] + 2)
    diff = (
        (stamps[:, None] == grid - 1).astype(float) - (stamps[:, None] == grid + 1)
    ) / 2
    n = s.d.N
    m = s.d.marks.ORIGIN + stop / n
    clock = s.d.marks.ORIGIN + stamps / n
    for k, value in enumerate(
        [-n * K, -n * m * K + T, -(n * m * m + 1 / n) * K + 2 * m * T - V / n]
    ):
        np.testing.assert_allclose(
            value, n * (diff.T * clock**k) @ diff, atol=5e-11, rtol=0
        )


def test_product_signs_need_no_partner_result():
    # Contract local ±1 measurements directly using their actual axes.
    rng = np.random.default_rng(20261216)
    size = 16
    packet = rng.normal(size=(size, 7)) + 1j * rng.normal(size=(size, 7))
    packet /= np.linalg.norm(packet)
    data = s.measure(packet)
    expected = []
    for h in s.forms(size):
        diag = np.vdot(packet, h.diagonal()[:, None] * packet).real
        real = tilt = 0.0
        for i in range(size):
            for j in range(i + 1, min(i + 5, size)):
                overlap = np.vdot(packet[i], packet[j])
                angle = (i - j) * pi / 6
                gain = h[i, j].imag / np.sin(angle)
                real += (h[i, j].real - gain * np.cos(angle)) * 2 * overlap.real
                tilt += gain * 2 * (overlap * np.exp(1j * angle)).real
        expected.append([diag, real, tilt])
    np.testing.assert_allclose(
        data["scores"], np.asarray(expected) / 2, atol=2e-12, rtol=0
    )
    # A local unitary on the discarded side cannot affect the E observer.
    changed = packet[:, ::-1] * np.exp(1j * np.arange(7))
    np.testing.assert_allclose(s.measure(changed)["scores"], data["scores"], atol=1e-12)


def test_hidden_trials_and_controls():
    for run, saved in zip(s.report()["rows"], SAVED["rows"], strict=True):
        for trial, old in zip(run["appointments"], saved["appointments"], strict=True):
            stamp = s.d.marks.ORIGIN + old["stop"] / s.d.N
            for entry in (trial, old):
                x = s.decode(entry["records"], stamp)
                np.testing.assert_allclose(
                    x, run["independent_scan"], atol=1e-8, rtol=0
                )
                np.testing.assert_allclose(x, entry["moments"], atol=1e-8, rtol=0)
                np.testing.assert_allclose(
                    [s.required(x, r) for r in s.RIMS],
                    old["eta_times_fraction"],
                    atol=1e-8,
                )
                assert entry["minimum_eta_one_side"] == pytest.approx(
                    old["minimum_eta_one_side"], abs=1e-8
                )
    early, centre, late, _, split, *_ = [r["appointments"][0] for r in SAVED["rows"]]
    assert late["moments"][1] / early["moments"][1] == pytest.approx(17 / 15)
    np.testing.assert_allclose(centre["moments"][:2], split["moments"][:2], atol=1e-10)
    assert centre["eta_times_fraction"][0] - split["eta_times_fraction"][0] > 0.05
    # A complex relative phase breaks the real polarization used to discard D.
    idx = np.array([360, 361])
    g = np.array([1, 1j]) / sqrt(pi)
    packet = s.packet(idx, g, 360)
    assert s.decode(s.measure(packet), 0.5)[0] == pytest.approx(-240)
    assert s.signs(idx, g)[0] > 0


def test_separate_teams_on_common_preparations():
    from ..action_probe import difference

    # A shared catalogue of pulse preparations. No records of the other team
    # enter either local decode. Both appointments are reserved in advance.
    for _, pieces in difference.m.ARMS:
        idx, g = s.d.source(1 / 80, pieces)
        for stop in s.d.STOPS:
            packet = s.packet(idx, g, stop)
            e = s.decode(s.measure(packet), s.d.marks.ORIGIN + stop / s.d.N)
            other = difference.recover(difference.observed(packet), stop)
            np.testing.assert_allclose(
                e, [other[x] for x in ("M", "E", "P")], rtol=0, atol=1e-8
            )
    for form in s.forms(s.d.SIZE):
        assert not np.any(form.diagonal(4).real)
        assert not np.any(form.diagonal(3).imag)
        assert not np.any(form.diagonal(1).imag)
