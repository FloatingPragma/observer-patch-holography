"""Preparation-independent spectra for signed increments in one disjoint layer."""

from itertools import product

import numpy as np
import pytest

ID = np.eye(81, dtype=np.int64)


def swap(i, j):
    return ID[np.arange(81).reshape((3,) * 4).swapaxes(i, j).ravel()]


P, Q = swap(0, 1), swap(2, 3)
C = swap(0, 2) + swap(1, 3) - swap(0, 3) - swap(1, 2)


def test_ray_average_exact():
    # Summing ninths of third roots gives the indicator on the left.
    for i, j, r, s in product(range(3), repeat=4):
        flat = (i + j - r - s) % 3 == 0 and (i * i + j * j - r * r - s * s) % 3 == 0
        assert flat + (i == j == r == s) == (i == r and j == s) + (i == s and j == r)


def test_integer_splitting():
    for a in (P, Q):
        assert np.array_equal(a @ C, -C @ a)
    c2 = C @ C
    for i, j in product((-1, 1), repeat=2):
        sector = (ID + i * P) @ (ID + j * Q)  # four times the joint projection
        assert np.trace(sector) == 4 * (6 if i == 1 else 3) * (6 if j == 1 else 3)
        assert np.trace(c2 @ sector) == 4 * 72
        if i == j:
            assert not np.any(c2 @ (c2 - 12 * ID) @ sector)
        else:
            assert not np.any((c2 - 4 * ID) @ sector)
    # Native integer operator, with factor 3/8 removed.
    k = 6 * ID - P - Q + C
    levels = {2: 6, 4: 48, 8: 21, 10: 6}
    residual = ID
    for j, root in enumerate(levels):
        assert np.trace(np.linalg.matrix_power(k, j)) == sum(
            m * v**j for v, m in levels.items()
        )
        residual = residual @ (k - root * ID)
    assert not np.any(residual)


def rays():
    yield from np.eye(3)
    for a, b in product(range(3), repeat=2):
        j = np.arange(3)
        yield np.exp(2j * np.pi * ((a * j * j + b * j) % 3) / 3) / np.sqrt(3)


def sign(site, ray):
    factors = [np.eye(3)] * 4
    factors[site] = 2 * np.outer(ray, ray.conj()) - np.eye(3)
    return np.kron(np.kron(*factors[:2]), np.kron(*factors[2:]))


def unitary(theta, psi):
    return (np.cos(theta) * ID + 1j * np.sin(theta) * P) @ (
        np.cos(psi) * ID + 1j * np.sin(psi) * Q
    )


def binary(x, y):
    """Operator for product mean, explicitly preserving both Lüders branches."""
    yes, no = (ID + x) / 2, (ID - x) / 2
    return yes @ y @ yes - no @ y @ no


def increments(u, ray, other):
    a, b = sign(0, ray), sign(other, ray)
    x, y = (u.conj().T @ z @ u for z in (a, b))
    single = 2 * (ID - binary(a, x))
    joint = 4 * ID + 2 * (binary(a, b) + binary(x, y))
    joint -= 2 * sum(binary(p, q) for p in (a, b) for q in (x, y))
    return np.stack((single, joint))


@pytest.mark.parametrize(
    "theta,psi", [(np.pi / 4, np.pi / 4), (0.32, -0.91), (np.pi / 4, 0), (0, 0)]
)
def test_independent_binary_records(theta, psi):
    u = unitary(theta, psi)
    s, t = np.sin(theta), np.sin(psi)
    rot = unitary((theta - np.pi / 2) / 2, (psi - np.pi / 2) / 2)
    expected = 0.75 * (s * s * (3 * ID - P) + t * t * (3 * ID - Q) + s * t * C)
    individual = 0.75 * s * s * (3 * ID - P)
    for other in (1, 2):
        raw = np.array([increments(u, r, other) for r in rays()])
        assert raw.shape == (12, 2, 81, 81)
        one, two = 9 / 8 * raw.mean(axis=0)
        np.testing.assert_allclose(one, individual, rtol=0, atol=1e-13)
        if other == 1:
            np.testing.assert_allclose(two, 0, rtol=0, atol=1e-13)
        else:
            np.testing.assert_allclose(
                two, rot.conj().T @ expected @ rot, rtol=0, atol=1e-13
            )
            eta = s * s + t * t
            split = np.sqrt(eta**2 + 12 * s * s * t * t)
            exact = 0.75 * np.repeat(
                [3 * eta - split, 2 * eta, 4 * eta, 3 * eta + split], [6, 48, 21, 6]
            )
            np.testing.assert_allclose(
                np.linalg.eigvalsh(two), exact, rtol=0, atol=1e-13
            )
            # A single basis gives a false zero on the all-equal word.
            assert max(abs(raw[:3, 1, 0, 0])) < 1e-13
            if theta:
                assert two[0, 0].real > 0.1
