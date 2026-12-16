"""Independent D scores, seed and held-out tests."""

import json
import numpy as np
import sympy as sp

from . import difference as v


def test_rational_seed_correction():
    z = sp.symbols("z", nonzero=True)
    eye = sp.eye(2)
    S = (z + 1 / z - 2) / 4
    R = (1 + S) * sp.Matrix([[0, 1], [1, 0]]) + (z - 1 / z) / (4 * sp.I) * sp.Matrix(
        [[1, -sp.I], [sp.I, -1]]
    )
    K = (2 - 4 * S**2) * eye - 2 * R
    C = K + R + (R - eye) / (2 * S**2)
    p = sp.Matrix([1, 1])

    def x(f):
        return -z * f.diff(z)

    def t(f):
        return x((S - 1) * x(f)) + sp.Matrix([[1, sp.I], [-sp.I, -1]]) * x(f) / 2

    assert (t(K * p / S) - 2 * C * p).applyfunc(sp.cancel) == sp.zeros(2, 1)


def test_sweep_identities_and_difference_tap():
    n = 44
    K, H, T = v.virtual(n)
    A, F, _, _ = v.d.forms(n)
    seed = np.zeros(n)
    seed[20:22] = 1
    for score, shift, parity in [(K, 0, 1), (H, K, -1), (T, 2 * H + K, 1)]:
        residual = F.conj().T @ score @ F - score - shift
        np.testing.assert_array_equal(residual[6:-6, 6:-6], 0)
        reverse = A.conj().T @ score.conj() @ A
        np.testing.assert_array_equal((reverse - parity * score)[6:-6, 6:-6], 0)
    np.testing.assert_array_equal((T @ seed)[6:-6], 0)
    raw = v.forms(n)
    other = v.forms(n, anchor=1)
    # An off-code single even cell is zero under one prefix and nonzero under another.
    assert seed @ raw[0] @ seed == 0
    assert seed @ other[0] @ seed == -2


def test_full_lag_polarization_at_one_stop():
    n = 52
    _, F, _, _ = v.d.forms(n)
    lags = np.arange(-7, 8)
    starts = np.zeros((n, 2), complex)
    starts[24:28] = [[1, 1], [1, 1], [0, -1], [0, -1]]

    def column(lag):
        return (
            np.linalg.matrix_power(F if lag <= 0 else F.conj().T, abs(int(lag)))
            @ starts
        )

    first, second = np.stack([column(lag) for lag in lags], axis=2).transpose(1, 0, 2)
    spectator = first.conj().T @ first
    j, k = lags[:, None], lags[None, :]
    # The unnormalized seeds have product norm squared 8.
    base = -4.0 * (j == k) + 2.0 * (abs(j - k) == 2)
    for anchor in (0, 1):
        for form, moment in zip(
            v.forms(n, anchor), [1, -(j + k) / 2, j * k], strict=True
        ):
            price = spectator * (second.conj().T @ form @ second)
            np.testing.assert_allclose(price.real, base * moment, atol=2e-10, rtol=0)
            np.testing.assert_array_equal(sum(v.m.split(form)), form)


def test_local_terminal_readings_against_both_controls():
    fresh = v.report()
    archive = json.loads(v.OUT.read_text())
    other = json.loads(v.m.OUT.read_text())
    for a, b, c in zip(fresh["rows"], archive["rows"], other["rows"], strict=True):
        assert a["name"] == b["name"] == c["name"]
        for before, replay, joint in zip(
            a["appointments"], b["appointments"], c["appointments"], strict=True
        ):
            assert before["stop"] == replay["stop"] == joint["stop"]
            for record in (before, replay):
                data = record["data"]
                assert np.shape(data["weighted"]) == (3, 11)
                got = v.recover(data, record["stop"])
                for ref in (
                    joint["reading"],
                    record["reading"],
                    dict(zip(["M", "E", "P"], c["signs"], strict=True)),
                ):
                    np.testing.assert_allclose(
                        [got[k] for k in got], [ref[k] for k in got], rtol=0, atol=2e-8
                    )


def test_frequency_orientation_and_missing_branch():
    # Verify the two ingredients in the norm obstruction on actual sweep symbols.
    for power in (3, 6, 9):
        k = 2.0**-power
        z = np.exp(1j * k)
        a, b = (1 - 1j) / 2, (1 + 1j) / 2
        F = np.array([[a, b / z], [b * z, a]]) @ np.array([[a, b], [b, a]])
        S, R = v.d.hermitian(-1j * F), v.d.hermitian(F)
        s = (np.cos(k) - 1) / 2
        np.testing.assert_allclose(S, np.eye(2) * s, atol=1e-14, rtol=0)
        vals, axes = np.linalg.eigh(R)
        p = 0.5 * abs(sum(axes[:, 0])) ** 2
        np.testing.assert_allclose(
            p, (1 - (1 + s) / np.sqrt(1 - s * s)) / 2, atol=1e-14, rtol=0
        )
        assert p > 0 and vals[0] < 0 and s < 0
        required = 2 - 2 * vals[0] - 4 * s * s
        # Small positive angles approach the negative-real branch without a gap.
        assert required * p > 4**power * (abs(1 - z) ** 2 / 2) * p
