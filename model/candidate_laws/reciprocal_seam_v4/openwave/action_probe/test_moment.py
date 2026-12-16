"""Exact finite stencils, terminal comparison and a separated-pulse control."""

import json
import numpy as np
import pytest
import sympy as sp

from . import moment as m


def test_local_identities_and_green_completion_exactly():
    # Gaussian dyadic entries. Within these sizes each sum is represented exactly.
    n = 44
    _, F, Q, L = m.d.forms(n)
    e, local, kernel = m.matrices(n)
    S = m.d.hermitian(-1j * F)
    seeds = np.zeros((n, 2), complex)
    seeds[20:24] = np.array([[1, 1], [1, 1], [0, -1], [0, -1]])
    for primitive, first, seed in [
        (e, L, seeds[:, 0]),
        (local - kernel, L - Q / 2, seeds[:, 1]),
    ]:
        delta = F.conj().T @ primitive @ F - primitive
        np.testing.assert_array_equal((delta - first - S)[4:-4, 4:-4], 0)
        np.testing.assert_array_equal(primitive @ seed, 0)
    np.testing.assert_array_equal((kernel @ F - F @ kernel)[4:-4, 4:-4], 0)
    np.testing.assert_array_equal(
        (4 * kernel @ S - m.d.hermitian(F) + np.eye(n) + S)[4:-4, 4:-4], 0
    )
    # Any finite convolution on this compact difference has zero cell sum.
    needed = (local @ seeds[:, 1]).reshape(-1, 2).sum(axis=0)
    np.testing.assert_array_equal(needed, [-0.5 - 0.5j, 0.5 + 0.5j])


def test_detector_axes_and_weights():
    n = 24
    i = np.arange(n)
    for matrix in m.matrices(n):
        reconstructed = np.zeros_like(matrix)
        for mode, part in enumerate(m.split(matrix)):
            if mode == 0:
                reconstructed += np.diag(np.diag(part))
                continue
            choose = np.zeros(n, int) if mode == 1 else (i // 2 ** (mode - 2)) % 2
            axes = np.array([1, 1j])[choose]
            # Two local signs, restricted to a single colour 2.
            detector = np.outer(axes, axes.conj())
            weights = np.triu((part / detector).real, k=1)
            reconstructed += (weights + weights.T) * detector
        np.testing.assert_array_equal(reconstructed, matrix)


def test_independent_sign_predictions_at_fixed_stops():
    rows = m.report()["rows"]
    saved = json.loads(m.OUT.read_text())["rows"]
    for row, prior in zip(rows, saved, strict=True):
        for shot, old in zip(row["appointments"], prior["appointments"], strict=True):
            for v in [old, shot]:
                recovered = m.recover(v["records"], v["stop"])
                np.testing.assert_allclose(
                    [recovered[k] for k in ("M", "E", "P")],
                    row["signs"],
                    atol=2e-8,
                    rtol=0,
                )
                assert v["reading"] == pytest.approx(recovered, abs=1e-9)
                assert abs(recovered["P"] - recovered["without_green"]) > 3e-5
        a, b = [z["reading"] for z in row["appointments"]]
        assert a == pytest.approx(b, abs=1e-9)
    first, _, _, plus, minus, _ = [v["appointments"][0]["reading"] for v in rows]
    for arm in (plus, minus):
        assert arm["M"] == pytest.approx(first["M"], abs=1e-9)
        assert arm["E"] == pytest.approx(first["E"], abs=1e-9)
        assert arm["P"] - first["P"] == pytest.approx(first["M"] / 32**2, abs=1e-9)
        assert first["inner"] - arm["inner"] > 0.65
    assert abs(plus["without_green"] - minus["without_green"]) > 7e-7


def test_e_only_seed_needs_different_correction():
    n = 44
    _, F, _, L = m.d.forms(n)
    e, _, _ = m.matrices(n)
    R, S = m.d.hermitian(F), m.d.hermitian(-1j * F)
    seed = np.zeros(n)
    seed[20:22] = 1
    second = 2 * (e @ R + R @ e) - (4 * S @ R - S)
    np.testing.assert_array_equal(second @ seed, 0)
    target = 2 * (L @ R + R @ L) + 2 * m.d.hermitian(-1j * F @ F)
    np.testing.assert_array_equal(
        (F.conj().T @ second @ F - second - target)[6:-6, 6:-6], 0
    )


def test_drift_identity_for_every_bulk_cell():
    z = sp.symbols("z", nonzero=True)
    a, c = (1 - sp.I) / 2, (1 + sp.I) / 2
    F = sp.Matrix([[a, c / z], [c * z, a]]) * sp.Matrix([[a, c], [c, a]])
    S = (z + 1 / z - 2) / 4
    P = sp.Matrix([[1, sp.I], [-sp.I, -1]]) / 2
    Q = sp.Matrix([[2 * S, sp.I * (1 - 1 / z)], [sp.I * (z - 1), -2 * S]])

    def deriv(x):
        return -z * x.diff(z)

    linear = 2 * (S - 1) * deriv(F) + P * F - F * P - F * Q
    constant = (
        (S - 1) * deriv(deriv(F))
        + (deriv(S) * sp.eye(2) + P) * deriv(F)
        - F * (deriv(Q) / 2 + S * sp.eye(2))
    )
    assert linear.applyfunc(sp.simplify) == sp.zeros(2)
    assert constant.applyfunc(sp.simplify) == sp.zeros(2)
