"""Centred quantum dipoles: direct vacuum coefficient vs both contours."""

from math import factorial
from itertools import combinations_with_replacement
import json
import argparse

import numpy as np
from scipy import sparse as sp
from scipy.integrate import quad

from .lattice import H, KAPPA, Q, HERE, lines, X


def panel(n=4):
    index = np.arange(n * n).reshape(n, n)
    D = np.eye(n * n)[index]
    edges = np.concatenate(
        [D - np.roll(D, d, axis=(0, 1)) for d in ((-1, 0), (0, -1), (-1, 1))]
    ).reshape(-1, n * n)
    val, L = np.linalg.eigh(edges.T @ edges)
    val, L = val[1:], L[:, 1:]
    # At each station the two parallel moves start at (x,0),(x,1).
    U = (edges @ L) / np.sqrt(val)
    support = index[[0, n // 2], :2].ravel()
    return val, U[support]


def bonds(g):
    F = lines.F
    h = np.array([[17, -F / 2, 0], [-F / 2, 16, -F / 2], [0, -F / 2, 17]])
    e, v = np.linalg.eigh(h)
    # Directed changes first on translated, then original. Subtract permanent means.
    coord = []
    for endpoint, sign in [(2, 1), (0, -1)]:
        outer = np.outer(v[endpoint], v[endpoint])
        coord.append(Q * sign * (outer - outer[0, 0] * np.eye(3)))
    return g * (e - e[0]), np.array(coord)


def field(val):
    """Vacuum return at fourth order can use at most two photons at once."""
    words = [
        w for r in range(3) for w in combinations_with_replacement(range(len(val)), r)
    ]
    lookup = {x: i for i, x in enumerate(words)}
    action = []
    for i in range(len(val)):
        start = [j for j, w in enumerate(words) if len(w) < 2]
        end = [lookup[tuple(sorted((*words[j], i)))] for j in start]
        amp = [np.sqrt(1 + words[j].count(i)) for j in start]
        c = sp.csr_matrix((amp, (end, start)), shape=(len(words), len(words)))
        action.append(c + c.T)
    phase = 2 * np.arcsin(H * np.sqrt(val) / 2)
    return np.array([sum(phase[j] for j in w) for w in words]), action


def branch(eig, kick, price):
    """Power series of R exp[−i(t kick + t² price)], ground eigenvalue through t⁴."""

    def term(order, v):
        out = 0
        for b in range(order // 2 + 1):
            a = order - 2 * b
            z = v
            for j in range(a):
                z = kick @ z
            for j in range(b):
                z = price @ z
            out = out + (-1j) ** (a + b) * z / (factorial(a) * factorial(b))
        return eig * out

    eigvec = [np.zeros(len(eig), complex)]
    eigvec[0][0] = 1
    coeff = [1.0]
    for n in range(1, 5):
        z = sum(term(n - j, v) for j, v in enumerate(eigvec))
        coeff.append(z[0])
        for j in range(1, n):
            z -= coeff[j] * eigvec[n - j]
        y = np.zeros_like(z)
        y[1:] = z[1:] / (1 - eig[1:])
        eigvec.append(y)
    np.testing.assert_allclose([coeff[1], coeff[3]], 0, atol=1e-14)
    return 1j * (coeff[4] - coeff[2] ** 2 / 2)


def quantum(g):
    val, U = panel()
    cost, create = field(val)
    gap, ops = bonds(g)
    levels = (gap[:, None, None] + gap[None, :, None] + cost).ravel()
    assert levels[1:].min() > 0 and levels.max() < 2 * np.pi
    eig = np.exp(-1j * levels)
    # First shear uses E with variance κ λ/(2 Ω), not the midpoint momentum.
    cov = np.sqrt(val / (1 - val / 36))
    electricity = [
        sum(w * a for w, a in zip(v * np.sqrt(cov / 2), create, strict=True)) for v in U
    ]
    left, right = [], []
    for Xop in ops:
        left.append(np.kron(Xop, np.eye(3)))
        right.append(np.kron(np.eye(3), Xop))

    def link(side, b):
        v = sum(sp.kron(m, electricity[b + i]) for i, m in enumerate(side))
        price = sp.kron(sum(m @ m for m in side), sp.eye(len(cost)))
        return (v * (H / np.sqrt(KAPPA))).tocsr(), (price * (H / (2 * KAPPA))).tocsr()

    x, y = link(left, 0)
    a, b = link(right, 2)
    result = branch(eig, x + a, y + b) - branch(eig, x, y) - branch(eig, a, b)
    assert abs(result.imag) < 1e-14
    return result.real


def contour(g):
    val, U = panel()
    gap, ops = bonds(g)

    def integrand(t, sign):
        s = 2 * (sign * np.cosh(t) - 1)
        D = 2 * np.sin(gap[1:]) / (s + 4 * np.sin(gap[1:] / 2) ** 2)
        q = ops[:, 0, 1:]
        transfer = -(U[:2] * (val / (val + s / H**2))) @ U[2:].T
        matrix = q.T @ transfer @ q
        return -((H / KAPPA) ** 2) * D @ (matrix**2) @ D / (2 * np.pi)

    return [
        quad(integrand, 0, 30, args=(sign,), epsabs=5e-18, epsrel=1e-11)[0]
        for sign in (1, -1)
    ]


def read():
    out = []
    for gap in (0.09, 0.45, 0.9):
        direct = quantum(gap / X)
        positive, edge = contour(gap / X)
        np.testing.assert_allclose(direct, positive - edge, atol=2e-15, rtol=0)
        out.append(dict(gap=gap, quantum=direct, imaginary=positive, zone_edge=edge))
    return out


if __name__ == "__main__":
    arg = argparse.ArgumentParser()
    arg.add_argument("--verify", action="store_true")
    out = HERE / "floquet.json"
    result = read()
    if arg.parse_args().verify:
        for j, k in zip(result, json.loads(out.read_bytes()), strict=True):
            for key in j:
                np.testing.assert_allclose(j[key], k[key], rtol=2e-8, atol=1e-15)
    else:
        out.write_text(json.dumps(result, indent=2) + "\n")
