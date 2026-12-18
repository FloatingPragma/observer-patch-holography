"""Certify a lower bound for free detection on any nine consecutive list boundaries."""

import numpy as np
from flint import acb, ctx

from ....base.release import Sector
from .steering import gates, sweep

Q = 2**25
SQUARE = Q * Q


def grid(z):
    """Integer real and imaginary parts, with common denominator Q."""
    return tuple(np.rint(a * Q).astype(np.int64) for a in (z.real, z.imag))


def product(a, b):
    """Exact numerator of a complex product, denominator Q²."""
    x, y = a
    z, w = b
    if x.shape[1] > 270 or any(t.dtype != np.int64 or np.max(abs(t.astype(float))) > 3 * Q
                              for t in (x, y, z, w)):
        raise ValueError("Check integer product bounds")
    # At most 2 × 270 × (3Q)^2 < 2^63, including both real products.
    return x @ z - y @ w, x @ w + y @ z


def gram(a):
    x, y = a
    return product((x.T, -y.T), a)


def list_matrix(sector):
    """Round the true one-list operator once. Check every coefficient enclosure."""
    n = len(sector.words)
    if n > 180:
        raise ValueError("Outside the certified size")
    with ctx.workprec(128):
        blocks = [block for step in gates(sector) for block in step]
        out = tuple(np.empty((n, n), dtype=np.int64) for _ in range(2))
        for j in range(n):
            col = [acb(0)] * n
            col[j] = acb(1)
            for i, z in enumerate(sweep(col, blocks)):
                for matrix, part in zip(out, (z.real, z.imag), strict=True):
                    r = round(float(part) * Q)
                    if not abs(part * Q - r) < 1:
                        raise ValueError("Inconclusive local rounding")
                    matrix[i, j] = r
        return out


def certify(case, word, fields):
    """The Cholesky algorithm proposes a witness. Integer products check it."""
    sector = Sector(case["edges"], dict(enumerate(word)), fields)
    n = len(sector.words)
    step = list_matrix(sector)
    eye = np.eye(n, dtype=np.int64)
    powers = [(Q * eye, 0 * eye)]
    for _ in range(8):
        powers.append(tuple((a + Q // 2) // Q for a in product(step, powers[-1])))
    sites = np.array([w.index(5) for w in sector.words])
    for i in range(len(word)):
        rows = tuple(np.vstack([a[sites == i] for a in part]) for part in zip(*powers, strict=True))
        x, y = gram(rows)
        shift = 14 * (SQUARE // 1024) * eye
        witness = np.linalg.cholesky((x + 1j * y - shift) / SQUARE).conj().T
        a, b = gram(grid(witness))
        # Sum in Python integers. The entrywise differences obey the product bounds.
        for xr, yr, ar, br, sr in zip(x, y, a, b, shift, strict=True):
            residual = sum(abs(int(r) - int(u) - int(s)) + abs(int(t) - int(v))
                           for r, t, u, v, s in zip(xr, yr, ar, br, sr, strict=True))
            if residual >= SQUARE // 1024:
                raise ValueError("Free-response lower bound failed")
