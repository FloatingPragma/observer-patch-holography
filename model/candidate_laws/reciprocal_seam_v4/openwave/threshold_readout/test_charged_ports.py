"""Infer the two-port inverse from signs only. Check an independent release."""

import json
from pathlib import Path

import numpy as np
from scipy.sparse import csc_matrix

from . import charged_ports as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())
UNIT = DATA["unit"]


def test_replay():
    m.verify(m.read(), DATA)


def test_record_and_forecasts():
    assert DATA["counts"] == [0, 4]
    assert DATA["held_layers"] == [[6, 2], [7, 1, 5], [4, 0], [3]]
    for key, expected, mixing in (
        ("positive", 0.938631, [0.032644, 0.306740]),
        ("upper", 0.865267, [0.420561, 0.364626]),
    ):
        panel = DATA[key]
        opening = np.array(panel["opening"]) / UNIT
        assert min(opening) > 0.005
        matrices = []
        for idx, row in enumerate(panel["lines"]):
            r = np.array(row["signs"]) / UNIT
            diff = r[..., 0] - r[..., 1]
            z = diff[:, 0] + 1j * diff[:, 1]
            assert min(abs(z.sum(1))) > 0.0026
            angle = -np.angle(z[1].sum() / z[0].sum())
            assert abs(angle - [-0.001375839, 0.012760746][idx]) < 2e-9
            a, b = z[0]
            v = z[0] / np.sqrt(opening)
            assert np.linalg.norm(v) > 0.015
            proj = np.eye(2) - np.outer(v, v.conj()) / np.vdot(v, v)
            d = np.array(row["inverse_1e8"]) @ [1.0, 1j] / 1e8
            np.testing.assert_allclose(d / np.trace(d), proj, rtol=0, atol=1e-8)
            assert abs(abs(proj[0, 1]) - mixing[idx]) < 1e-6
            matrices.append(proj)
            target = np.array(row["held"]) / UNIT
            c = np.array(
                [abs(phase.conjugate() * a + b) ** 2 for phase in m.PHASES]
                + [abs(a) ** 2 + abs(b) ** 2]
            )
            np.testing.assert_allclose(target, 0.5 + c / 2, rtol=0, atol=1e-12)
            # Interference disappears when the third holder keeps a mark.
            assert abs(target[0] - target[-1]) > 7e-7
            assert abs(target[0] + target[1] - 2 * target[-1]) < 3e-12
            zprod = (target[0] - target[1] + 1j * (target[2] - target[3])) / 2
            assert abs(zprod - a * b.conjugate()) < 2e-12
        assert abs(np.linalg.norm(matrices[0] - matrices[1], 2) - expected) < 1e-6


def test_general_complex_ports_and_dark_line():
    rng = np.random.default_rng(7483)
    q = np.linalg.qr(rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8)))[0]
    u = q @ np.diag(np.exp(1j * np.arange(8) * 0.34)) @ q.conj().T
    y = np.eye(8)[:, :2]
    # A finite argument tests the sign of the inverse and contraction.
    z = 0.918 - 0.25j
    gf = y.T @ np.linalg.solve(np.eye(8) - z * u, y)
    d = m.boundary(csc_matrix(u), y, 1 / z)
    assert np.linalg.norm(np.eye(2) - d, 2) <= 1
    np.testing.assert_allclose(d, np.linalg.inv(gf), atol=1e-12, rtol=0)
    d = m.boundary(csc_matrix(u), y, 1.0)
    assert np.linalg.norm(d @ (y.T @ q[:, 0])) < 1e-12
    phase = np.exp(0.17j)
    np.testing.assert_allclose(
        m.boundary(csc_matrix(u * phase), y, phase), d, atol=1e-12, rtol=0
    )
    # If the ports miss an exact line, the compressed inverse need have no zero.
    radial = 0.999999
    dark = q[:, 1:3]
    g = dark.conj().T @ np.linalg.solve(np.eye(8) - radial * u, dark)
    assert np.linalg.svd(np.linalg.inv(g), compute_uv=False).min() > 0.33


def test_unconditional_sign_and_two_copy_normalizations():
    g = m.h.s.Guide()
    words = g.data[0]
    pick = np.repeat(words[:, 7] == 1, 5)
    rng = np.random.default_rng(712)
    vectors = []
    for label in (4, 5):
        z = rng.normal(size=g.eye.shape[0]) + 1j * rng.normal(size=g.eye.shape[0])
        z *= np.repeat(words[:, 9] == label, 5)
        vectors.append(z / np.linalg.norm(z))
    x, t = vectors
    swap = g.gates[8][0]
    ul = np.repeat(
        np.isin(words[:, 8:], [4, 5]).all(1) & (words[:, 8] != words[:, 9]), 5
    )
    signs = m.local_sign(g, x, t, pick)
    for i, phase in enumerate([1, -1j]):
        u = (x + phase * t) / np.sqrt(2)
        for j, mask in enumerate([pick, ~pick]):
            for k, s in enumerate([1, -1]):
                projected = ((u + s * (swap @ u)) / 2)[mask & ul]
                assert abs(signs[i, j, k] - np.linalg.norm(projected) ** 2) < 1e-13
    # The two disjoint marked branches plus the reference span at most three rays.
    # Compress isometrically before constructing the two actual tensor copies.
    _, r = np.linalg.qr(np.column_stack([t, pick * (swap @ x), (~pick) * (swap @ x)]))
    a, b, c = r.T

    def even(v):
        return np.linalg.norm((np.kron(v, a) + np.kron(a, v)) / 2) ** 2

    trial = [even(phase * b + c) for phase in m.PHASES] + [even(b) + even(c)]
    np.testing.assert_allclose(m.held(g, x, t, pick), trial, rtol=0, atol=1e-13)
