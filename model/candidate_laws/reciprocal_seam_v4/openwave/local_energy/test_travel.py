"""Replay the two exterior panels, calibrated packets and silent endpoints."""

import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
import pytest
import sympy as sp

from ...runner import check
from ..joint_field.vacuum import G, modes
from . import aperture, emission, window
from .reach import matrices


@pytest.mark.parametrize("study", [aperture, emission, window])
def test_record(study):
    check(
        study.read(), json.loads(Path(study.__file__).with_suffix(".json").read_bytes())
    )


def test_exterior_gain_and_failed_inverse():
    c, _, k, _ = matrices()
    _, _, w, areas, lam, _, lift, z, _ = modes()
    free = (w / areas) @ w.T / 9
    np.testing.assert_allclose(free, np.array(k, float), atol=1e-15)
    support = {c.index[e] for e in aperture.PATCH}

    def expand(s):
        return s | set(
            np.where(np.any(w[:, np.any(w[list(s)] != 0, axis=0)], axis=1))[0]
        )

    first = expand(support)
    second = expand(first)
    one, two = aperture.panels(c, free)
    assert set(np.flatnonzero(~one)) == first
    assert set(np.flatnonzero(~two)) == second
    assert min(lam / 9) > 1 / 8 and max(lam / 9) < 1
    norm = np.linalg.norm(lift, axis=0)
    assert min(norm) ** 2 > 9
    rows = np.vstack([lift[one], lift[two] * z.conj()]) / norm
    assert 0.00362 < np.linalg.svd(rows, compute_uv=False)[-1] < 0.00364
    assert np.linalg.matrix_rank(rows[: one.sum()]) < 26
    numer = np.array((aperture.SCALE * k).tolist(), dtype=object)
    numer = np.vectorize(int, otypes=[object])(numer)
    fourth, br, bi = aperture.candidates(free, one, two)
    with pytest.raises(AssertionError):
        aperture.certify(numer, one, two, fourth, br * 0, bi * 0)
    with pytest.raises(AssertionError):
        aperture.certify(numer, one, two, fourth * 0, br, bi)


def test_packet_gates_and_opposite_launches():
    c, axes, k, _, lift, z = emission.inputs()
    n = len(z)
    h = np.zeros(1 + 2 * n, complex)
    h[0] = 1
    packets = []
    gates = []
    for x, index in enumerate(axes):
        # In the orthogonal normal coordinates the inverse is column-wise.
        v = lift.T @ np.array(k[:, index], float).ravel() / (lift**2).sum(0)
        v /= np.linalg.norm(v)
        packets.append(v)
        m = np.zeros((len(h), len(h)))
        m[1 + x * n : 1 + (x + 1) * n, 0] = v
        gates.append(expm(-1j * G * (m + m.T)))
        assert np.all(abs(v) > 1e-12)
    order = [0, 1, 0, 1]
    for i, (centre, tips) in zip(order, emission.walk(z, packets, order), strict=True):
        h = gates[i] @ (np.r_[1, z, z] * h)
        np.testing.assert_allclose(h, np.r_[centre, tips.ravel()], atol=1e-14)

    # The spectator |tip,vacuum> does not participate. Its phase reads
    # the complex amplitude at the other end using independent copies.
    r = c.index[5, 21]
    signal = lift[r] @ (z * packets[0])
    for phase in (1, -1, 1j, -1j):
        out = gates[0][1 : 1 + n, 0] * z / np.sqrt(2)
        electric = np.zeros((1 + n, 1 + n))
        electric[0, 1:] = electric[1:, 0] = lift[r]
        v = np.r_[phase / np.sqrt(2), out]
        observed = np.vdot(v, electric @ v).real
        expected = np.sin(G) * (phase.conjugate() * signal).imag
        assert abs(observed - expected) < 1e-13
        if abs(phase.real):
            assert abs(observed) > 1e-6
        else:
            assert abs(observed) < 1e-13


@pytest.mark.parametrize("wide", [False, True])
def test_endpoint_constraints_and_minimum(wide):
    c, _, k, _ = matrices()
    coord, report = window.solve(c, wide)
    C, a, axes, faces, links, price, panels, drives = window.system(c)
    chosen = links if wide else axes
    p, f = [x * coord for x in panels[0]]
    assert sum(f) == 0
    for t in range(5):
        if t in (0, 4):
            assert p[chosen, :].is_zero_matrix and f[faces, :].is_zero_matrix
        target = sp.zeros(2, 1)
        if t == 1 + int(wide):
            target[int(wide)] = sp.Rational(1, report["denominator"])
        assert p[axes, :] == target
        # Check the published pulse in independent second-order form.
        if t == 0:
            prev = p - C * a * f / 3
        prev, p = p, 2 * p - prev - k * p
        f -= C.T * prev / 3
        assert p - prev == C * a * f / 3
    if wide:
        assert p[axes, :].is_zero_matrix
    rows = [
        q for t in (0, 4) for q in (panels[t][0][chosen, :], panels[t][1][faces, :])
    ]
    kernel = sp.Matrix.vstack(*rows, *drives[1:4]).nullspace()
    assert len(kernel) == 52 - report["rank"]
    assert (sp.Matrix.hstack(*kernel).T * price * coord).is_zero_matrix
    assert 0 < (coord.T * price * coord)[0] <= 1
