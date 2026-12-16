"""Check the moving compression by applying every density transfer on side three."""

from itertools import combinations, product

import numpy as np

from .. import plane
from . import moving


def orbitals():
    x = np.array([[0, 1], [1, 0]])
    y = np.array([[0, -1j], [1j, 0]])
    z = np.diag([1, -1])
    beta = np.kron(z, np.eye(2))
    basis = {}
    grid = list(product(range(3), repeat=3))
    green = {}
    for p in grid:
        if not any(p):
            basis[p] = np.eye(4)
            continue
        a, b, d = np.array(p)*2*np.pi/3
        u, v, r, split = plane.horizontal(a, b)
        h = np.kron(x, u*x+v*y+plane.C*np.sin(d)*z)+beta*(r+plane.C*(1-np.cos(d)))
        basis[p] = np.linalg.eigh(h)[1]
        diagonal = 5-2*np.cos(d)
        green[p] = diagonal/(diagonal**2-split**2)
    return grid, basis, green


def gram(grid, basis, q, determinants):
    # Rows are the resulting occupation lists, including states outside the shell.
    rows = {}
    for j, p in enumerate(grid):
        target = tuple((a+b) % 3 for a, b in zip(p, q, strict=True))
        overlaps = basis[target].conj().T @ basis[p]
        dest = 4*grid.index(target)
        for i, bits in enumerate(determinants):
            for src in range(4*j, 4*j+4):
                if not bits & (1 << src):
                    continue
                rest = bits ^ (1 << src)
                parity = (rest % (1 << src)).bit_count()
                for end in range(dest, dest+4):
                    if rest & (1 << end):
                        continue
                    sign = (-1)**(parity+(rest % (1 << end)).bit_count())
                    new = rest | (1 << end)
                    if new not in rows:
                        rows[new] = np.zeros(len(determinants), complex)
                    rows[new][i] += sign*overlaps[end % 4, src % 4]
    matrix = np.array(list(rows.values()))
    return matrix.conj().T @ matrix


def test_all_moving_orbitals():
    grid, basis, kernel = orbitals()
    sea = sum(3 << (4*j) for j in range(1, len(grid)))
    forward = 4*grid.index((1, 0, 0))
    reverse = 4*grid.index((2, 0, 0))
    added = [sea | (1 << (forward+i)) | (1 << a) | (1 << b)
             for i in (2, 3) for a, b in combinations(range(4), 2)]
    vacant = [(sea ^ (1 << (reverse+i))) | 15 for i in (0, 1)]
    states = added+vacant
    assert len(set(states)) == 14 and all(s.bit_count() == 55 for s in states)
    response = sum(g*gram(grid, basis, q, states) for q, g in kernel.items())
    result = moving.bounds(3, pad="0")
    e, t, g = (float(result[key]) for key in ("free", "trial", "exchange"))
    m = plane.KAPPA*plane.bulk((3, 3, 3))
    matrix = e*np.eye(14)+plane.KAPPA*response/27
    low = np.linalg.eigvalsh(matrix[:12, :12])
    assert min(low) >= t-g-1e-12 and max(low) <= t+4*m+3*g+1e-12
    assert abs(matrix[5, 5]-t) <= g+1e-12
    assert np.linalg.norm(matrix[12:, 12:]-(t+2*m+g)*np.eye(2)) < 1e-12
    mixing = np.linalg.svd(matrix[12:, :12], compute_uv=False)
    assert np.max(abs(mixing-float(result["coupling"]))) < 1e-12
    assert max(np.linalg.eigvalsh(matrix)) <= float(result["upper"])
