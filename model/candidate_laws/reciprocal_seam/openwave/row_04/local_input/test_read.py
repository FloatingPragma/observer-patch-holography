"""Check the derivatives, source acceptance and history phases independently."""

from math import factorial
import json
import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_04.local_input import read as r


def test_four_phase_alias():
    rng = np.random.default_rng(17)
    v = rng.normal(size=(16, 16)) + 1j * rng.normal(size=(16, 16))
    for op in (np.linalg.qr(v)[0], np.eye(16, k=2), np.eye(16, k=4)):
        z = r.PHASES[None, :] * np.sqrt(r.STEP * np.arange(4))[:, None]
        amplitudes = np.array([z**i / np.sqrt(factorial(i)) for i in range(16)])
        raw = np.einsum("iab,ij,jab->ab", amplitudes.conj(), op, amplitudes) * np.exp(
            -(abs(z) ** 2)
        )
        assert abs(r.derivative(raw) - op[1, 1]) < r.polynomial_error()
        if op[0, 2] == 1:
            assert abs(r.derivative(raw[:, ::2])) > 0.7


def test_actual_oscillator():
    # Exact one-line Weyl evolution in a truncated number basis, including
    # the case of a nonvacuum shared input and a changed rotation.
    a = np.diag(np.sqrt(np.arange(1, 40)), 1).astype(complex)

    def displacement(z):
        return expm(z * a.conj().T - z.conjugate() * a)

    s = np.array([[np.exp(-0.4j)]])
    v = np.array([[np.exp(-0.65j)]])

    def diag(x):
        return np.diag(x[0, 0] ** (3 * np.arange(40)))

    w = 0.13 + 0.22j
    for y in (s, v):
        op = diag(s).conj().T @ displacement(-w) @ diag(y) @ displacement(w)
        high = np.array(
            [
                (displacement(b).conj().T @ op @ displacement(b))[0, 0]
                for b in 0.5 * r.PHASES
            ]
        )
        assert abs(r.affine(high[None, :], op[0, 0])[0] - op[1, 1]) < 1e-12
        for u in (0, 0.1 + 0.3j, -0.1 - 0.3j):
            expected = (displacement(u).conj().T @ op @ displacement(u))[0, 0]
            assert (
                abs(r.echo(np.array([w]), s, y, 0, 3, np.array([u])) - expected) < 1e-13
            )
    op = diag(s).conj().T @ displacement(-w) @ diag(s) @ displacement(w)
    raw = [
        (displacement(x).conj().T @ op @ displacement(x))[2, 2] for x in (0, 0.2, -0.2)
    ]
    assert abs(abs(raw[1] * raw[2] / raw[0] ** 2) - 1) < 1e-12


def test_unknown_basis():
    # Rebuild a full input certificate in an unrelated complex frame.
    G = np.eye(52)
    J = np.block(
        [[np.zeros((26, 26)), G[:26, :26]], [-G[:26, :26], np.zeros((26, 26))]]
    )
    rng = np.random.default_rng(789)
    A = rng.normal(size=(26, 26)) + 1j * rng.normal(size=(26, 26))
    U = np.linalg.qr(A)[0]
    u = 2 * np.vstack([U.real, U.imag])
    np.testing.assert_allclose(r.incident(G, J, u, -u, G), r.EYE, atol=1e-13)
    with pytest.raises(ValueError):
        r.incident(G, J, u, -u, G + np.eye(52) * 1e-4)
    with pytest.raises(ValueError):
        r.incident(G, J, u, u, G)
    u[:, -1] = u[:, 0]
    with pytest.raises(ValueError):
        r.incident(G, J, u, -u, G)


def test_raw_scores():
    file = json.loads((r.HERE / "result.json").read_bytes())
    assert file == r.run()
    for row in file["contacts"]:
        for key, target, trial in [
            ("calibration_raw", "lines", 0),
            ("held_raw", "held_packets", 1),
        ]:
            raw = np.array(
                [[r.prior.read(pair) for pair in block] for block in row[key]]
            )
            vac = r.prior.read(row["comparisons"][trial]["signs"])
            ref = np.array(list(map(r.prior.read, row[target])))
            np.testing.assert_allclose(r.affine(raw, vac), ref, rtol=0, atol=2.1e-8)
        for trial in row["comparisons"]:
            empty = r.prior.read(trial["signs"])
            signs = np.array(
                [[r.prior.read(a), r.prior.read(b)] for a, b in trial["opposite"]]
            )
            scores = 2 * np.log(abs(empty)) - np.log(abs(signs)).sum(axis=1)
            assert abs(scores.sum() - trial["sum_loss"]) < 1e-9
            assert abs(scores.max() - trial["max_loss"]) < 1e-9
            quiet = (
                trial["test"] == "ordinary"
                or trial["test"] == "wrapped"
                and trial["wait"] == 13
            )
            assert scores.max() < 1e-9 if quiet else scores.max() > 0.07
            powers = np.array(list(map(r.prior.read, trial["powers"])))
            avg = (powers * np.exp(0.001 * np.arange(4))) @ [-11, 18, -9, 2] / 0.006
            assert abs(avg - r.prior.read(trial["mixed"])) < 1e-9
