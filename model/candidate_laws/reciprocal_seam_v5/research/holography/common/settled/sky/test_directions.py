"""Independent coverage checks for occupancy readout and heralded preparation."""

from fractions import Fraction
from itertools import pairwise, product

import numpy as np
from scipy.linalg import null_space

from . import sky

TOL = 1e-12


def pulse(n, i):
    eye = np.eye(n)
    p = eye.copy()
    p[[i, i + 1]] = p[[i + 1, i]]
    return (1 - 1j) * eye / 2 + (1 + 1j) * p / 2


def rank(items):
    a = np.asarray(items).reshape(len(items), -1)
    return np.linalg.matrix_rank(np.column_stack([a.real, a.imag]), tol=1e-9)


def test_overlapping_circles():
    for start in (0, 2):
        for i in range(3):
            u = sky.product([i + start]) * np.exp(1j / 108)
            assert np.max(abs(u - pulse(6, i + start))) < TOL
    first, second = pulse(3, 0), pulse(3, 1)
    w = first @ second.conj().T
    assert np.trace(w) - 1 == 0.5 and abs(np.linalg.det(w) - 1) < TOL
    x = w - w.conj().T
    y = first @ x @ first.conj().T
    axes = [x, y, x @ y - y @ x]
    assert rank(axes) == 3
    bases = [np.pad(v, ((i, 1 - i), (i, 1 - i))) for i in range(2) for v in axes]
    assert rank(bases) == 6
    matrices = bases + [a @ b - b @ a for a in bases[:3] for b in bases[3:]]
    assert rank(matrices) == 8
    assert all(
        np.linalg.norm(m.sum(axis=0)) < TOL and abs(np.trace(m)) < TOL for m in matrices
    )


def pair(s):
    a = np.sqrt(max(0, 2 - abs(s) ** 2))
    return np.array([s + a, s - a]) / 2


def complete(before, after):
    # Orthonormalise the common uniform column off both two-frames.
    frames = []
    for v in (before, after):
        ones = np.ones(4)
        u = ones - v @ (v.conj().T @ ones)
        three = np.column_stack([v, u / np.linalg.norm(u)])
        frames.append(np.column_stack([three, null_space(three.conj().T)]))
    a, b = frames
    b[:, -1] *= np.linalg.det(a) / np.linalg.det(b)
    return b @ a.conj().T


def test_projective_and_heralded():
    for theta, phi in product(np.linspace(0, np.pi, 13), np.linspace(0, 2 * np.pi, 13)):
        u, v = np.cos(theta / 2), np.sin(theta / 2) * np.exp(1j * phi)
        z = np.array([[u, -v.conjugate()], [v, u]], complex)
        before = np.pad(z, ((0, 2), (0, 0)))
        after = np.zeros_like(before)
        for j in (0, 1):
            s = z[:, j].sum()
            after[2 * j : 2 * j + 2, j] = pair(s)
            phase = s.conjugate() / abs(s) if abs(s) > TOL else 1
            prepared = np.r_[phase * z[:, j], pair(2**0.5 - abs(s))] / np.sqrt(2)
            assert abs(prepared.sum() - 1) < TOL
            assert abs(np.linalg.norm(prepared) - 1) < TOL
            assert abs(np.linalg.norm(prepared[:2]) ** 2 - 0.5) < TOL
        w = complete(before, after)
        assert abs(np.linalg.det(w) - 1) < TOL
        assert np.max(abs(w.conj().T @ w - np.eye(4))) < TOL
        assert np.max(abs(w.sum(axis=1) - 1)) < TOL
        p = w[:2, :2]
        assert np.max(abs(p.conj().T @ p - np.outer(z[:, 0], z[:, 0].conj()))) < TOL


def test_three_site_limit():
    # The singleton bound is attained in closure for the symmetric input.
    sym = np.array([1, 1, 0]) / np.sqrt(2)
    anti = np.array([1, -1, 0]) / np.sqrt(2)
    ones = np.ones(3) / np.sqrt(3)
    target = np.array([1, 0, 0])
    a = sym - ones * (sym @ ones)
    b = target - ones * (target @ ones)
    a /= np.linalg.norm(a)
    b /= np.linalg.norm(b)
    rot = (
        np.column_stack([ones, b, np.cross(ones, b)])
        @ np.column_stack([ones, a, np.cross(ones, a)]).T
    )
    assert abs((rot @ sym)[0] ** 2 - 8 / 9) < TOL
    assert abs((rot @ anti)[0]) < TOL
    assert abs(np.linalg.det(rot) - 1) < TOL


def test_phase_and_control():
    a, b, c = [pulse(4, i) for i in range(3)]
    loop = b.conj().T @ c @ b
    opposite = a @ a @ loop.conj().T @ a @ a
    op = opposite[:2, :2] @ loop[:2, :2]
    assert np.max(abs(op - np.diag([3 + 1j, 3 - 1j]) / 4)) < TOL
    assert np.max(abs(op.conj().T @ op - 5 / 8 * np.eye(2))) < TOL
    assert abs(op[1, 1] / op[0, 0] - (4 - 3j) / 5) < TOL
    leaked = (opposite @ loop)[:2, :2] - op
    assert np.max(abs(leaked - np.array([[0, 3 / 8], [0, 0]]))) < TOL
    # First substep alone has input-dependent success.
    assert np.max(abs(loop[:2, :2].conj().T @ loop[:2, :2] - np.diag([1, 5 / 8]))) < TOL
    for sign in (-1, 1):
        qubit = sky.prepare("X", sign)[2:4]
        assert abs(qubit[1] - sign * qubit[0]) < TOL


def test_finite_echo_net():
    # Gaussian integer pair with common denominator 2**n.
    # Factor repeated triples to keep this enumeration small.
    points = set()
    vectors = {(1 + 0j, 0j, 0j)}
    checks = {4: (5, 1, 2), 8: (14, 3, 16), 12: (73, 13, 256)}
    for n in range(13):
        new = set()
        for a, b, c in vectors:
            diff = a - b
            numerator = int(diff.real) ** 2 + int(diff.imag) ** 2
            r = 1 - Fraction(numerator, 4**n)
            if r >= 0:
                points.add(r)
            new.add((a + b - 1j * diff, a + b + 1j * diff, 2 * c))
            new.add((2 * a, b + c - 1j * (b - c), b + c + 1j * (b - c)))
        vectors = new
        if n in checks:
            z = sorted(points)
            count, num, den = checks[n]
            assert z[0] == 0 and z[-1] == 1 and len(z) == count
            assert max(b - a for a, b in pairwise(z)) == Fraction(num, den)
