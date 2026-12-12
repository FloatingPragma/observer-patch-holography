"""Finite colour-singlet lines, including a positive-vector energy enclosure."""

from functools import lru_cache
from itertools import combinations, permutations
from math import isqrt

import numpy as np
from scipy.sparse import coo_matrix, diags
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import eigsh, splu

from ....electric import CHARGE_THIRDS, swap_term
from ..neutral_singlet_profile.measure import make_registers

UNIT = 10**8
WORDS = sorted(set(permutations((1, 1, 2, 2, 3, 3))))


@lru_cache(None)
def basis():
    # Rational change of coordinates, checked in the full colour words.
    # The signed columns diagonalize the sums of exchanges of each
    # colour place with its predecessors. Only the identities below matter.
    change = np.array(
        [
            [-2, 0, 0, 2, -1],
            [1, 1, -1, 1, 1],
            [-3, 1, 1, -1, -1],
            [-2, 0, 2, 0, 0],
            [4, 0, 0, 0, 0],
        ]
    )
    y = make_registers()[6][:90, :5].toarray() @ change
    norms = np.diag(y.T @ y)
    assert np.all(norms > 0) and np.array_equal(y.T @ y, np.diag(norms))
    reps = []
    for j in range(5):
        p = list(range(6))
        p[j], p[j + 1] = j + 1, j
        sy = y[[WORDS.index(tuple(w[t] for t in p)) for w in WORDS]]
        rep = 6 * (y.T @ sy) // norms[:, None]
        assert np.array_equal(y @ rep, 6 * sy)
        assert (rep - np.diag(np.diag(rep))).min() == 0
        reps.append(rep)
    return y, norms, reps


def patterns(n, p):
    for colours in combinations(range(n), 6):
        weak = set(range(n)) - set(colours)
        for lower in combinations(sorted(weak), 2 - p):
            yield tuple(1 if i in colours else 5 if i in lower else 4 for i in range(n))


class Target:
    """P has p=1, N has p=0. Each contact includes the dressed swap."""

    def __init__(self, n, p):
        assert n in (8, 9) and p in (0, 1)
        self.n, self.p = n, p
        self.sites = list(patterns(n, p))
        self.index = {s: j for j, s in enumerate(self.sites)}
        _, norms, reps = basis()
        self.metric = np.tile(norms, len(self.sites))
        self.flux = np.cumsum(np.array(CHARGE_THIRDS)[self.sites], axis=1)
        assert np.all(self.flux[:, -1] == 3 * p)
        rr, cc, vv = [], [], []
        for i, s in enumerate(self.sites):
            for k in range(n - 1):
                a, b = s[k : k + 2]
                word = s[:k] + (b, a) + s[k + 2 :]
                j = self.index[word]
                t = swap_term(a, b, int(self.flux[i, k]))
                assert (t.left, t.right, t.flux, t.amplitude) == (
                    b,
                    a,
                    self.flux[j, k],
                    1,
                )
                assert np.array_equal(
                    np.delete(self.flux[i], k), np.delete(self.flux[j], k)
                )
                # 108 (I - S)/2 per contact. Colour rank changes
                # only on an exchange of two adjacent colours.
                if a == b == 1:
                    u = reps[s[:k].count(1)]
                    h = 9 * (6 * np.eye(5, dtype=int) - u)
                    for v, w in zip(*np.nonzero(h)):
                        rr.append(5 * i + v)
                        cc.append(5 * j + w)
                        vv.append(h[v, w])
                elif i != j:
                    for v in range(5):
                        rr.extend([5 * i + v] * 2)
                        cc.extend([5 * i + v, 5 * j + v])
                        vv.extend([54, -54])
        self.contact = coo_matrix((vv, (rr, cc))).tocsr()
        g = diags(self.metric, dtype=int)
        assert (g @ self.contact - self.contact.T @ g).nnz == 0
        assert connected_components(self.contact, directed=False)[0] == 1
        edges = self.contact.tocoo()
        assert max(edges.data[edges.col != edges.row]) < 0

    def boundary(self):
        assert self.n == 9
        return (np.array(self.sites)[:, [0, -1]] != 4 + self.p).sum(axis=1)

    def operator(self, b, electric=True, held=False):
        diag = 6 * ((self.flux[:, :-1] + b) ** 2).sum(axis=1) * int(electric)
        if held:
            scale = 54 if held is True else held
            assert isinstance(scale, int)
            diag += scale * self.boundary()
        return self.contact + diags(np.repeat(diag, 5), dtype=int, format="csr")

    def lowest(self, b, electric=True, held=False):
        h = self.operator(b, electric, held)
        root = np.sqrt(self.metric)
        physical = diags(root) @ h @ diags(1 / root) / 108
        e, v = eigsh(physical, k=1, which="SA", tol=1e-14, v0=np.ones(len(root)))
        # A shifted inverse solve repairs relative accuracy in tiny tails.
        solve = splu((physical - diags(np.full(len(root), e[0] - 1e-6))).tocsc())
        u = v[:, 0]
        for _ in range(3):
            u = solve.solve(u)
            u = u / np.linalg.norm(u)
        if u.sum() < 0:
            u = -u
        assert u.min() > 0
        coord = u / root
        band = certify(h, coord)
        amplitudes = coord.reshape(-1, 5) @ basis()[0].T
        assert abs(np.sum(amplitudes**2) - 1) < 1e-12
        return band, float(e[0]), amplitudes


def certify(h, coord):
    """Exact Collatz bounds. No floating-point accuracy premise."""
    t = coo_matrix(h)
    assert t.data.dtype.kind == "i"
    x = [round(float(a) * 10**33) for a in coord]
    assert min(x) > 0
    hx = [0] * len(x)
    for i, j, a in zip(t.row, t.col, t.data):
        hx[i] += int(a) * x[j]
    ratios = [UNIT * y // (108 * v) for y, v in zip(hx, x)]
    return [min(ratios), max(ratios) + 1]


def receiver(n, p, b, electric=True):
    """Crossing-link price plus the mobile receiver, less common load."""
    a, z = (b + 3 * p) ** 2, b**2
    if not electric:
        a = z = 0
    crossing = a + z
    if n == 9:
        lo = crossing * UNIT // 18
        return [lo, lo + 1], crossing / 18, np.array([1.0])
    # 36 times the lower receiver energy is
    # 18 + a + z - sqrt((a-z)^2 + 324).
    root = isqrt(((a - z) ** 2 + 324) * UNIT**2)
    base = (2 * crossing + 18 + a + z) * UNIT - root
    energy, v = np.linalg.eigh(np.array([[9 + z, -9], [-9, 9 + a]]) / 18)
    return [(base - 1) // 36, base // 36 + 1], crossing / 18 + energy[0], abs(v[:, 0])
