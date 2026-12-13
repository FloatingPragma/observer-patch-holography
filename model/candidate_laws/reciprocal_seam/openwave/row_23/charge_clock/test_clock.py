"""Independent inverse output amplitudes, seam recurrence, sharp charges and windows."""

from fractions import Fraction
import json

import numpy as np
import pytest

from . import study as s

data = json.loads(s.FILE.read_bytes())


@pytest.fixture(scope="module")
def chart():
    t, c, a, d, _, sha = s.src.chart(1, False)
    assert sha == data["archive_sha256"]
    return t, c.toarray(), a, d.toarray()


def test_receipt():
    s.check(s.run(), data, s.TOL)


def test_census_and_calibration(chart):
    t, C, A, D = chart
    L = D @ D.T
    G = np.linalg.pinv(L)
    # Independent single-colour changes, including non-adjacent destinations.
    choices = []
    for h in np.flatnonzero(L.diagonal() == 3):
        for x in np.flatnonzero(L[h] == -1):
            for y in np.flatnonzero(L[h] == 0):
                choices.append((G[x, x] + G[y, y] - 2 * G[x, y], h, x, y))
    least = min(choices)[0]
    assert least < 2 / 3
    assert abs((3 + least) / 18 - float(Fraction(data["floor"]))) < 1e-13
    assert sorted((h, x) for p, h, x, _ in choices if p < least + 1e-9) == [
        tuple(r["contact"]) for r in data["cases"][:4]
    ]
    for i, r in enumerate(data["cases"]):
        h, x = r["contact"]
        q = np.zeros(80)
        q[r["tips"]] = 1
        q[h] = -3
        e = np.linalg.lstsq(D, q, rcond=None)[0]
        j = np.zeros_like(e)
        j[t.seams.index((min(h, x), max(h, x)))] = 3 * np.sign(x - h)
        H = np.linalg.lstsq(D, q + D @ j, rcond=None)[0]

        def w(y):
            return y @ y / 18

        np.testing.assert_allclose(
            [w(e + j) - w(e), w(H - j) - w(H)],
            np.array(r["sharp"]) / s.U,
            atol=1e-12,
            rtol=0,
        )
        if i == 0:
            u = np.zeros_like(e)
            u[t.seams.index((20, 78))] = 1
            np.testing.assert_allclose(
                [w(e + u) - w(e), w(H + u) - w(H)],
                np.array(data["cross"]["pilot"]) / s.U,
                atol=1e-12,
                rtol=0,
            )


def test_terminal_and_windows(chart):
    t, C, A, D = chart
    # Use seam eigenvectors, independent of the face basis.
    lam, V = np.linalg.eigh((C / A) @ C.T)
    lam, V = lam[-26:], V[:, -26:]
    theta = np.arccos(1 - lam / 18)
    energy = 6 * np.sin(theta)
    n = np.arange(data["horizon"] + 1)
    rot = np.exp(-1j * np.outer(n, theta))
    # c1 sends the bright vector to blank and acts as identity on the dark word.
    bright = np.array([-1, 1]) / np.sqrt(2)
    inv = np.vstack((bright, np.eye(2) - np.outer(bright, bright)))
    U, Vv = (inv * bright).T
    for row in data["cases"]:
        h, x = row["contact"]
        k = t.seams.index((min(h, x), max(h, x)))
        d = 3 * np.sign(x - h) * V[k] / np.sqrt(18 * energy)
        q = np.zeros(80)
        q[row["tips"]] = 1
        q[h] = -3
        e = np.linalg.lstsq(D, q, rcond=None)[0]
        J = np.zeros_like(e)
        J[k] = 3 * np.sign(x - h)
        cost = (np.dot(e + J, e + J) - np.dot(e, e)) / 18
        gap = cost - d**2 @ energy
        # Price before each terminal write. The moved output puts back +d.
        phase = np.exp(1j * (-gap * n / 6 + rot.imag @ (d * d)))
        dv = (rot - 1) * d
        norm = np.sum(abs(dv) ** 2, axis=1)
        beats = phase * np.exp(-norm / 2)
        blank = U[0] ** 2 + Vv[0] ** 2 + 2 * U[0] * Vv[0] * beats.real
        stay = U[1] ** 2 + Vv[1] ** 2 + 2 * U[1] * Vv[1] * beats.real
        move = U[2] ** 2 + Vv[2] ** 2 + 2 * U[2] * Vv[2] * beats.real
        assert np.max(abs(blank + stay + move - 1)) < 1e-13
        charge = phase * np.exp(-1j * (rot.imag @ (d * d)))
        vac = np.exp(-np.sum(d * d))
        empty = vac * abs(U[2] + Vv[2] * charge) ** 2
        mixed = (Vv[:2] @ Vv[:2]) * (abs(dv) ** 2 @ energy) + (
            U[2] ** 2 + Vv[2] ** 2
        ) * cost
        cross = 2 * U[2] * Vv[2] * beats * (gap + ((dv + d) * d) @ energy)
        base = 2 * U[2] * Vv[2] * charge * gap * vac
        regular = mixed + cross.real
        altered = mixed + (base + (-1) ** n * (cross - base)).real
        # For the altered flight the vacuum-to-one matrix element reverses.
        # Redressing the two unshifted exits then changes their mean work.
        mean = rot * d
        mean[1::2] *= 1 - 2 * vac
        shifted = 2 * (cost - gap) - 2 * (mean.real * d) @ energy
        altered += (Vv[:2] @ Vv[:2]) * (shifted - abs(dv) ** 2 @ energy)
        fixed = mixed + (cross / charge).real
        raw = np.array([regular, mixed, move, empty, altered, fixed]).T
        np.testing.assert_allclose(
            raw[data["ages"]], np.array(row["samples"]) / s.U, atol=1e-12, rtol=0
        )
        # Independent recurrence of the total unwrapped relative phase.
        E = np.zeros_like(e)
        flux = np.zeros_like(A)
        value = 0.0
        for age in range(301):
            assert abs(np.exp(1j * value) - phase[age]) < 1e-10
            value -= J @ (J + 2 * e + E) / 108
            flux -= C.T @ (E + J) / 3
            E += C @ (flux / A) / 3
        for band in row["bands"]:
            b = band["stride"]
            ratio = np.exp(-band["rate"] / data["rate_unit"])
            weights = ratio ** n[::b] * (1 - ratio**b) / (1 + ratio**b)
            weights[1:] *= 2
            np.testing.assert_allclose(
                weights @ raw[::b], np.array(band["bills"]) / s.U, atol=1e-12, rtol=0
            )


def test_crossing():
    a, b = data["cases"][0], data["cases"][-1]
    D = (b["sharp"][0] - a["sharp"][0]) / s.U
    assert abs(D - data["cross"]["price"] / s.U) < 2e-12
    for u, v, row in zip(a["bands"], b["bands"], data["cross"]["bands"], strict=True):
        raw = 4 * (np.array(v["bills"]) - u["bills"]) / s.U / D
        np.testing.assert_allclose(
            raw[[0, 1, 5]], np.array(row["read"]) / s.U, atol=1e-10, rtol=0
        )
        if row["rate"] == 300:
            assert raw[0] > 0.52
        if row["rate"] == 320:
            assert raw[0] < 0.481
        assert abs(raw[1] - 1) < 1e-9 and raw[5] < 0.038


def test_single_visitor(chart):
    t, C, A, D = chart
    j = np.zeros(len(t.seams))
    j[t.seams.index((9, 37))] = -1
    E0 = -D[6]
    E = j * 0
    flux = A * 0
    phase = 0.0
    pulses = {}
    for gate in data["cross"]["direct"]["gates"]:
        for i, z in enumerate(gate["echo"]):
            pulses[gate["age"] + i - 1] = complex(*z) / s.U
        assert abs(gate["prediction"] - gate["measured"]) < 2e-9 * s.U
    for age in range(max(pulses) + 1):
        if age in pulses:
            assert abs(np.exp(1j * phase) - pulses[age] / abs(pulses[age])) < 2e-11
        phase -= j @ (j + 2 * E0 + E) / 108
        flux -= C.T @ (E + j) / 3
        E += C @ (flux / A) / 3
    first, last = data["cross"]["direct"]["gates"]
    assert first["measured"] > 2.21 * s.U and last["measured"] < -1.90 * s.U
