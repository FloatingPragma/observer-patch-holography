"""Controls for the conditional transport and one-square calculations."""

import json
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad
from scipy.linalg import eigh_tridiagonal, expm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import fixed_separation
import transported_aperture as ap


def test_targets_match_octet_and_rescaling():
    ref = ap.contrast(8)
    assert ref["target"] == F(1, 10**13)
    assert (
        ref["target"] * ref["endpoint_lower_over_target"]
        == fixed_separation.bounds()["free_contrast_lower"]
    )
    for d in (3, 8, 14, 21, 52, 248):
        row = ap.contrast(d)
        assert (
            row["endpoint_lower_over_target"] == ref["endpoint_lower_over_target"] > 2
        )
        assert (
            row["smoothed_home_lag_two_lower"]
            == 4 * row["smoothed_home_difference_lower"] ** 2
        )


def test_rotation_average_by_quadrature():
    for t in (2, 4, 8, 16):
        n = t**4
        for p in (3, 4, 5):
            g = F(1, t**p)
            # Integrate the trace of the rotation minus identity. Avoid
            # subtraction near zero in both this integral and the nth power.
            q = quad(lambda r, g=g: 4 * r**2 * np.sin(r * float(g) / 2) ** 2, 0, 1)[0]
            variance = -(2 * n / 5) * np.expm1(n * np.log1p(-q))
            low, high = ap.column_variance(n, g)
            tol = 8 * np.spacing(variance)
            assert float(low) - tol <= variance <= float(high) + tol
            if p == 4:
                assert high == F(2, 25)
        assert ap.column_variance(n, 0) == (0, 0)
    assert ap.column_variance(n, F(1, t**3))[0] > 20
    assert ap.column_variance(n, F(1, t**5))[1] < F(1, 3000)


PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]]) / 2


def rotation(v):
    return expm(1j * np.einsum("a,aij->ij", v, PAULI))


def magnetic(u, g):
    return 2 * np.einsum("aij,ji->a", PAULI, u).imag / g


def test_frame_cancellation_and_trace_formula():
    rng = np.random.default_rng(9924)
    for g in (1 / 2, 1 / 4, 1 / 8):
        x = rng.normal(size=3)
        u = rotation(g * x)
        energy = np.linalg.norm(u - np.eye(2)) ** 2 / g**2
        b = magnetic(u, g)
        assert 2 * energy - b @ b == pytest.approx(g**2 * energy**2 / 4)
        # The selected horizontal edge occurs in the two opposite orientations.
        reverse = magnetic(u.conj().T, g)
        assert np.linalg.norm(b + reverse) < 1e-14
        r = rotation(rng.normal(size=3))
        assert np.linalg.norm(magnetic(r @ u @ r.conj().T, g) + reverse) > 0.01


def test_column_selection_no_shared_face_or_route_collision():
    columns = {(i, j) for i in (1, 5, 9) for j in (3, 7, 11)}
    vertical = {(i, j, k, 2) for i, j in columns for k in range(2, 6)}
    horizontal = {(i, j, k, 0) for i, j in columns for k in range(8, 16, 2)}

    def plus(x, a):
        return tuple(z + int(i == a) for i, z in enumerate(x))

    for x in np.ndindex(13, 13, 17):
        for a, b in ((0, 1), (1, 2), (0, 2)):
            edges = {(*x, a), (*x, b), (*plus(x, a), b), (*plus(x, b), a)}
            assert len(edges & (vertical | horizontal)) <= 1

    def path(i, j, k):
        return (
            {(h, 0, 0, 0) for h in range(i)}
            | {(i, h, 0, 1) for h in range(j)}
            | {(i, j, h, 2) for h in range(k)}
        )

    for i, j, k, _ in horizontal:
        assert len(path(i, j, k) & vertical) == 4
        assert not (path(i, j - 1, k) & vertical)
        assert not ((path(i, j, k) | path(i, j - 1, k)) & horizontal)


def test_axis_controls_and_actual_equivariant_complement():
    assert ap.axis_residues(8) == [3] * 7
    assert ap.axis_residues(8, 1) == [0] * 7
    # Solve the congruences independently by testing every incident residue.
    possible = {0}
    for j in range(7):
        possible = {
            x
            for x in range(4)
            for y in possible
            for h in range(4)
            if (y - x + 4 * h - int(j == 0)) % 4 == 0
        }
        assert possible == {3} and 0 not in possible
    # A winding prediction is possible on a periodic axis. Delete edge 0.
    rng = np.random.default_rng(7)
    edges = [rotation(x) for x in rng.normal(size=(7, 3))]
    gauge = [rotation(x) for x in rng.normal(size=(8, 3))]

    def predict(u):
        return np.linalg.multi_dot(u).conj().T

    transformed = [
        gauge[j + 1] @ u @ gauge[(j + 2) % 8].conj().T for j, u in enumerate(edges)
    ]
    assert np.allclose(
        predict(transformed), gauge[0] @ predict(edges) @ gauge[1].conj().T
    )
    for i in range(7):
        inputs = [np.eye(2)] * 7
        inputs[i] = -np.eye(2)
        assert np.trace(predict(inputs)) == -2


@pytest.mark.parametrize("k", [2, 4, 8, 16])
def test_full_space_enclosures_against_longer_matrix(k):
    bounds = ap.square(k)
    c = 2 * k * k
    j = np.arange(25 * k)
    eig, vec = eigh_tridiagonal(
        2 * c + j * (j + 2) / c,
        np.full(len(j) - 1, -float(c)),
        select="i",
        select_range=(0, 1),
    )
    assert eig[0] < 5 < eig[1]
    v = vec[:, 0]
    # Drop the spurious index -1, retain leakage above the last mode.
    w = np.convolve(v, [-c, 2 * c, -c])
    vals = {
        "ground": eig[0],
        "V": v @ w[1:-1],
        "V_squared": w[1:] @ w[1:],
        "twice_V_minus_b_squared": (w[1:] @ w[1:]) / (4 * k**2),
    }
    for name, x in vals.items():
        a, b = bounds[name]
        assert a <= 1e8 * x <= b and b - a == 1
    with pytest.raises(ArithmeticError):
        ap.square(k, count=2)


def test_receipt():
    report = json.loads(json.dumps(ap.report(), default=str))
    assert report == json.loads(
        (ROOT / "receipts/transported_aperture.json").read_text()
    )
    assert not report["periodic_continuum_gap_claim"]
