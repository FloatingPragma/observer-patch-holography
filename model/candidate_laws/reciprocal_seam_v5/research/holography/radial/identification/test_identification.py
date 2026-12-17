"""Checks for the independently replayable v5 carrier comparison."""

import json

import numpy as np
import pytest

from .identify import GAIN, HERE, RESULT, THETA, analyze, calibration, clocks, signed


def test_receipt():
    result = analyze()
    assert json.loads(RESULT.read_text()) == result
    assert result["clock"]["fourth_vs_second_separation_lower"] > 1.39
    assert result["angular"]["slow_rank"] == 3
    normalized = result["calculated_sector"]["ratios_without_32pi_squared"]
    assert normalized["direct"]["monopole"] == normalized["direct"]["quadrupole"]
    assert normalized["whitened"]["quadrupole"] == 0.96


def test_independent_offsets_and_gains():
    table = []
    for arm in [0, 1]:
        for lag in [96, 97, 98, 107]:
            t = lag + 84 * arm
            u = 0.21 + 0.13 * arm + (0.11 + 0.0001 * arm) * np.exp(1j * THETA * t)
            n = 2000000
            table.append(
                {
                    "arm": arm,
                    "exposures": t,
                    "counts": [n, round(n * u.real), round(n * (0.35 + u.imag))],
                }
            )
    result = clocks(table)
    assert abs(result["fit_phase_and_radius"][0] - result["hand_phase"]) < 1e-5


def test_wrong_sign_and_no_visibility():
    rows = json.loads((HERE / "counts.json").read_text())["level10"]["clock"]
    for row in rows:
        n, c, s = row["counts"]
        row["counts"] = [n, c, n - s]
    with pytest.raises(AssertionError):
        clocks(rows)
    for row in rows:
        row["counts"] = [100000, 50000, 50000]
    with pytest.raises(ValueError, match="unresolved"):
        clocks(rows)


def test_ordered_spin_and_symmetric_pair():
    """Independent operator-level check on a constant plus slow subspace."""
    x = signed(calibration()[0][30, :, :, 1]) / GAIN
    g = np.eye(4)[0]
    vectors = np.column_stack([np.zeros(12), x])
    X = np.array([np.outer(g, v) + np.outer(v, g) for v in vectors])
    p = np.array([0, 1, 4, 5, 8, 9])
    for t in [1, 96, 182]:
        z = np.exp(-1j * t * THETA)
        U = np.diag([1, z, z, z])
        C = np.array([[g @ U.conj().T @ a @ U @ b @ g for a in X[p]] for b in X[p]])
        np.testing.assert_allclose(C, z * x[p] @ x[p].T, atol=1e-12)
        T = (np.eye(6) - 1 / 6) * np.sqrt(5 / 4) + 1 / (6 * np.sqrt(2))
        pairs = np.array([np.kron(a, a) for a in X[p]])
        operators = np.einsum("ij,jkl->ikl", T, pairs)
        V = np.kron(U, U)
        h = np.kron(g, g)
        paired = np.array(
            [[h @ V.conj().T @ a @ V @ b @ h for a in operators] for b in operators]
        )
        np.testing.assert_allclose(paired, np.eye(6) * z**2, atol=1e-12)
