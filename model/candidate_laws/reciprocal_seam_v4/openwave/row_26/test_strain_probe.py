"""Independent mode calculation, control pulses and the boundary ambiguity."""

import json
import numpy as np
import pytest
from . import strain_probe as p
from .history_check import compare


def test_replay():
    data = p.read()
    compare(data, json.loads(p.OUT.read_bytes()))
    for name, row in data["score_trials"].items():
        scores = [z["Q"] for z in row["stops"]]
        expected = [3, 3] if name == "remote6" else [4, 2]
        np.testing.assert_allclose(scores, expected, rtol=0, atol=1e-12)


@pytest.mark.parametrize("n", [4, 6])
def test_spectral_derivative(n):
    # Direct diagonalisation, using no endpoint locality. Other modes have arbitrary costs.
    delta = np.diff(np.eye(n), axis=0)
    a, b = (np.eye(n) - (1 + 1j) * d.T @ d / 2 for d in (delta[1::2], delta[::2]))
    f = b @ a
    vals, v = np.linalg.eig(f)
    assert np.min(abs(vals[:, None] - vals + np.eye(n))) > 0.2
    assert min(abs(v[0])) > 0.1
    p0 = 2 * np.eye(n) - (1 - 1j) * f - (1 + 1j) * f.conj().T
    rng = np.random.default_rng(n)
    for trial in range(5):
        cost = rng.normal(size=n)
        h = (v * cost) @ v.conj().T
        if trial == 0:
            h = p0
        np.testing.assert_allclose(h @ f, f @ h, rtol=0, atol=1e-13)

        def contrast(pair):
            def mean(angle):
                z = p.launch(n, pair, angle)
                return np.vdot(z, h @ z).real

            gap = mean(0) - mean(np.pi)
            d = 1e-5
            assert abs((mean(np.pi / 2 + d) - mean(np.pi / 2 - d)) / d + gap) < 1e-9
            return gap

        near = contrast((2, 1))
        remote = contrast((3, 4)) if n == 6 else 0
        for x, sign in [(0.75, 1), (0.25, -1)] if n == 6 else [(0.5, 0)]:
            w = np.arccos(x)
            lo, hi = [
                v[:, np.argmin(abs(vals - np.exp(-1j * (np.pi / 2 + s * w))))]
                for s in (-1, 1)
            ]

            def energy(z):
                return np.vdot(z, h @ z).real

            y = (energy(hi) - energy(lo)) / (2 * np.sin(w))
            assert abs(y - near - sign * remote) < 1e-12
            u = (hi / hi[0] - lo / lo[0]) / (2 * np.sin(w))
            np.testing.assert_allclose(
                u,
                (1 + 1j) * np.array([0, -1, 1, sign, -sign, 0][:n]),
                rtol=0,
                atol=1e-13,
            )


def test_no_branch_offset_repairs_both():
    data = json.loads(p.OUT.read_bytes())["spectral_hypothesis"]
    w = np.arccos([0.75, 0.5, 0.25])
    s = np.sin(w)
    assert data["lower_bound"] > 0.05618
    for offset in [-1.5, 0, 0.45, data["cancel_remote_offset"]]:
        x = p.shifts(w, 2 * s - w + offset)
        residual = x["near4"] - x["near6"] + data["remote_weight"] * x["remote6"]
        assert abs(residual - data["irreducible_difference"]) < 1e-12
        assert max(abs(x["near4"] - x["near6"]), abs(x["remote6"])) > 0.05618
