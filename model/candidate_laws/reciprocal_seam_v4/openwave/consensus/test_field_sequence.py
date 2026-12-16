"""Independent phase probes and checks of four complete reply probabilities."""

import json
from math import sqrt
import numpy as np
from scipy.linalg import expm
from . import field_sequence as f


def test_continuum_calibration():
    c = f.target(256)
    np.testing.assert_allclose(f.target(180), c, rtol=0, atol=2e-11)
    np.testing.assert_allclose(c, c.conj().T, rtol=0, atol=1e-13)
    # ∫f (tf)'=∫f²/2 by integration by parts.
    from scipy.integrate import quad

    n = quad(lambda x: np.exp(2 - 2 / (1 - x * x)), -1, 1, epsabs=1e-13, epsrel=1e-13)[
        0
    ]
    assert abs(c[0, 1] - 1j * np.pi * f.GAIN**2 * n / 2) < 1e-12
    assert abs(f.gaussian(c[::-1, ::-1]) - f.gaussian(c).conjugate()) < 1e-13
    for k in (1, 4, 64):
        assert abs(f.kick(c[::-1, ::-1], k) - f.kick(c, k).conjugate()) < 1e-13


def independent(c, M):
    # Build the actual tensor product of M finite probes, with a different
    # Gram factor. Apply the outcome matrices in order, without a word expansion.
    e, u = np.linalg.eigh(c)
    x = (u * np.sqrt(e)) @ u.conj().T
    eye = np.eye(3**M)

    def lift(r):
        A = np.zeros((3, 3), complex)
        A[1:, 0] = r
        A[0, 1:] = r.conjugate()
        h = sum(
            np.kron(np.kron(np.eye(3**i), A), np.eye(3 ** (M - i - 1)))
            for i in range(M)
        )
        return expm(1j * h / sqrt(M))

    a, b = x.T
    U, V, T = lift(a), lift(b), lift(a + b)
    joint = []
    for flag, next_gate in ((1, V), (-1, T)):
        tmp = (eye + flag * U)[:, 0] / 2
        for sign in (1, -1):
            joint.append(np.linalg.norm((eye - 1j * sign * next_gate) @ tmp / 2) ** 2)
    return joint, (U @ V)[0, 0]


def test_adaptive_tree():
    W = f.s.ordered(f.s.apparatus(40))
    for N in (5, 12, 20):
        c = f.measured(N, W)
        for m in (1, 2, 3):
            truth, phase = independent(c, m)
            np.testing.assert_allclose(f.script(c, m), truth, atol=2e-13, rtol=0)
            assert abs(f.kick(c, m) - phase) < 2e-13


def test_budget_and_receipt():
    doc = f.report()
    old = json.loads(f.OUT.read_text())

    def compare(x, y):
        if isinstance(x, dict):
            assert set(x) == set(y)
            for k in x:
                compare(x[k], y[k])
        elif isinstance(x, list):
            for a, b in zip(x, y, strict=True):
                compare(a, b)
        else:
            assert abs(x - y) < 2e-9

    compare(doc, old)
    target = np.array(doc["continuum"]["adaptive"])
    for row in doc["panels"]:
        for t in row["comparisons"]:
            assert t["error_at_fixed_covariance"] < t["bound"]
            assert abs(sum(t["adaptive"]) - 1) < 1e-11
    r = doc["panels"][-1]
    assert r["N"] == 384
    trials = r["comparisons"]
    tv = [np.linalg.norm(t["adaptive"] - target, 1) / 2 for t in trials]
    assert np.all(np.diff(tv) < 0)
    assert tv[0] > 0.0473 and tv[-1] < 0.0000253
    assert trials[-1]["error_to_limit"] < 8.41e-5
    assert trials[-1]["bound"] < 0.000933


def test_independent_gaussian_tree():
    # Gaussian Weyl identities evaluate a leaf without the finite-guide simulator.
    c = f.target(180)
    angle = c[0, 1].imag
    x = np.array([1, 0])

    def damp(v):
        return np.exp(-(v @ c.real @ v) / 2)

    leaf = []
    for choice, v in ((1, np.array([0, 1])), (-1, np.array([1, 1]))):
        shift = damp(v) * np.sin(2 * angle) + choice * np.sin(angle) * (
            damp(v + x) + damp(v - x)
        )
        for sign in (1, -1):
            leaf.append((1 + choice * damp(x)) / 4 + sign * shift / 8)
    np.testing.assert_allclose(leaf, f.script(c), atol=1e-13, rtol=0)
