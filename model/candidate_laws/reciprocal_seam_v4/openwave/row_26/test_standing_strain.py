"""Exact finite standing subspaces and controls on the two pressure comparisons."""

import json

import numpy as np

from . import standing_strain as m
from .history_check import compare

DATA = json.loads(m.OUT.read_bytes())


def test_replay():
    compare(m.read(), DATA)
    assert DATA["chart"] == m.wall.s.chart()
    for row in DATA["runs"]:
        k = row["k"]
        pressure = 1 + np.cos(k)
        np.testing.assert_allclose(row["pressure"], pressure, atol=1e-13, rtol=0)
        assert abs(row["score"] - 2 - pressure) < 1e-13
        assert abs(row["transport"] - pressure) < 1e-10
        np.testing.assert_allclose(
            row["angles"]["phases"],
            np.pi / 2 + np.array([-1, 1]) * np.arccos(pressure / 2),
            atol=1e-13,
            rtol=0,
        )


def test_exact_stationarity_and_local_response():
    for n, c in [(6, -1), (4, 0), (6, 1)]:  # c = 2 cos(q)
        eye = np.eye(n)
        j = np.arange(n)
        turns = []
        for h in (1, 0):
            perm = j.copy()
            for i in range(h, n - 1, 2):
                perm[i], perm[i + 1] = i + 1, i
            turns.append((eye + 1j * eye[perm]) / (1 + 1j))
        a, b = turns
        f = b @ a
        # x = twice the cosine by ring distance. Use its integer recurrence.
        x = [2, c]
        for _ in range(n - 2):
            x.append(c * x[-1] - x[-2])
        r = m.ring(n)
        scaled = np.array(x)[(r[:, None] - r[None, :]) % n]
        # scaled = 2N rho = N times the orthogonal projector.
        assert scaled.trace() == 2 * n
        np.testing.assert_array_equal(scaled @ scaled, n * scaled)
        for u in turns:
            np.testing.assert_array_equal(u @ scaled @ u.conj().T, scaled)
        p = 1 - c / 2
        assert not ((f @ f + 1j * p * f - eye) @ scaled).any()
        assert np.trace(f @ scaled) == -1j * p * n
        # Endpoint pulse in the observed marker relative to the uniform word.
        z = eye[0]
        seq = []
        for raw in DATA["pulse"][str(n)]:
            hit = np.array(raw)
            v = (hit[0, 0] - hit[0, 1]) + 1j * (hit[1, 0] - hit[1, 1])
            np.testing.assert_allclose(v, z, atol=1e-13, rtol=0)
            seq.append((scaled[0] @ z) / 2)
            z = f @ z
        u, v, w, t, y = seq
        assert u * w - v * v == (4 - c * c) / 8
        assert w == u - 1j * p * v and t == v - 1j * p * w and y == w - 1j * p * t
        # Individual local scores from the full three-site turns.
        diff = np.diff(eye, axis=0)
        odd = diff[:, :, None] * diff[:, None, :] / 2
        q = 2 * (odd[0] + odd[-1]).astype(complex)
        for i in range(1, n - 1):
            h = i - (i - 1) % 2
            local = eye - (1 + 1j) * odd[h]
            q += odd[h] + 2 * local.conj().T @ odd[2 * i - 1 - h] @ local
        assert np.trace(q @ scaled) == 2 * n * (2 + p)


def test_discriminating_margins():
    x, y, z = DATA["runs"]
    v, w = x["current"], z["current"]
    a, b, c = [r["pressure"] for r in [x, y, z]]
    # Best common coefficient multiplying branch speed. Equal and opposite errors.
    gain = (a + c) / (v + w)
    r = DATA["phase_residual"]
    assert abs(a - gain * v - r) < 1e-12 and abs(c - gain * w + r) < 1e-12
    assert r > 0.311
    # Best affine multiple of sine. It touches all three error limits.
    e = DATA["score_residual"]
    assert e > 0.0717
    line = (np.array([a, b, c]) + e * np.array([-1, 1, -1])) / np.sin(
        [x["k"], y["k"], z["k"]]
    )
    assert abs(line @ [1, -2, 1]) < 1e-12
    # A missing four-holder control would let a line through the two six-holder points.
    assert abs((a + c) / np.sqrt(3) - b) > 0.154
