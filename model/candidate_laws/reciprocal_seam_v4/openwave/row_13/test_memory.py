"""Check the projected action on unitary completions and the reference choice."""

from pathlib import Path
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import memory as r

SOURCE = json.loads(r.Path(r.escape.__file__).with_suffix(".json").read_bytes())


def test_records_and_inconsistent_control():
    check(r.read(), json.loads(Path(r.__file__).with_suffix(".json").read_bytes()))
    impulse = r.moments(SOURCE)
    with pytest.raises(np.linalg.LinAlgError):
        r.certify(r.gram([impulse[0]] * 6))
    # A common rephasing translates every line, leaving the bound invariant.
    shifted = [z * np.exp(0.73j * n) for n, z in enumerate(impulse)]
    r.certify(r.gram(shifted))
    np.testing.assert_allclose(
        np.linalg.eigvalsh(r.gram(shifted)),
        np.linalg.eigvalsh(r.gram(impulse)),
        rtol=0,
        atol=1e-14,
    )


def test_variation_and_memory():
    # Complete the first five response moments in two incompatible ways.
    # Both must realize the same source-memory coefficients through order five.
    a = r.moments(SOURCE)
    v, gates, _ = r.completions(a)
    for u in gates:
        frame = np.linalg.qr(v, mode="complete")[0]
        hidden = frame[:, 6:]
        g = hidden.conj().T @ u @ hidden
        b = v.conj().T @ u @ hidden
        c = hidden.conj().T @ u @ v
        first = v.conj().T @ u @ v
        k = [first] + [b @ np.linalg.matrix_power(g, j) @ c for j in range(4)]
        for j, row in enumerate(SOURCE["memory"], 1):
            reconstructed = sum(k[t] @ a[j - 1 - t] for t in range(j))
            np.testing.assert_allclose(a[j], reconstructed, atol=1e-13, rtol=0)
            assert abs(row["return_kernel_norm"] - np.linalg.norm(k[j - 1], 2)) < 1e-13
        eye = np.eye(len(u))
        for w in (0.1, 0.81, 2.1):
            z = np.exp(1j * w)
            cayley = 2j * (eye - z * u) @ np.linalg.inv(eye + z * u)
            np.testing.assert_allclose(cayley, cayley.conj().T, rtol=1e-11, atol=1e-11)
            # Vary the eliminated amplitudes first. The hidden variation is zero.
            h = -np.linalg.solve(
                hidden.conj().T @ cayley @ hidden, hidden.conj().T @ cayley @ v
            )
            lifted = v + hidden @ h
            np.testing.assert_allclose(hidden.conj().T @ cayley @ lifted, 0, atol=1e-11)
            response = z * first + z**2 * b @ np.linalg.solve(np.eye(len(g)) - z * g, c)
            reduced = 2j * (np.eye(6) - response) @ np.linalg.inv(np.eye(6) + response)
            np.testing.assert_allclose(
                reduced, v.conj().T @ cayley @ lifted, rtol=1e-11, atol=1e-11
            )


def test_monochromatic_and_reference():
    rng = np.random.default_rng(203)
    h = rng.normal(size=(13, 13))
    u = expm(1j * (h + h.T))
    angles, frame = np.linalg.eigh(h + h.T)
    initial = frame[:, :6]
    bank = [initial.T @ np.linalg.matrix_power(u, j) @ initial for j in range(6)]
    g = r.gram(bank)
    assert np.linalg.matrix_rank(g, tol=1e-10) == 6
    np.testing.assert_allclose(np.linalg.eigvalsh(g)[-6:], 6, atol=1e-12, rtol=0)
    assert abs(np.exp(1j * angles[0]) - bank[1][0, 0]) < 1e-13
