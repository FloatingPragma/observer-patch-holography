"""Two exact standing waves of the full Level 4 sphere, certified by finite elimination."""

import networkx as nx
import numpy as np
from scipy.sparse.csgraph import reverse_cuthill_mckee

from ..measure import require, Survey

PORTS = [10, 14, 430, 434]


def shell(s):
    """Kernel of dual adjacency, equivalently L u = 6 A u. Rank via GF(65537)."""
    p = 65537
    graph = s.dual
    nodes = np.arange(len(graph))
    A = nx.to_scipy_sparse_array(graph, nodelist=nodes, dtype=np.int64, format="csr")
    order = reverse_cuthill_mckee(A, symmetric_mode=True)
    M = A[order, :][:, order].toarray()
    n = len(M)
    band = max(abs(np.subtract(*np.nonzero(M))))
    pivots = []
    free = []
    for j in range(n):
        r = len(pivots)
        active = np.flatnonzero(M[r:, j]) + r
        if len(active) == 0:
            free.append(j)
            continue
        b = active[0]
        M[[r, b]] = M[[b, r]]
        stop = min(n, j + 2 * band + 1)
        require(not M[r, stop:].any(), "Band")
        M[r, j:stop] = M[r, j:stop] * pow(int(M[r, j]), -1, p) % p
        # After the swap, the displaced pivot's previous slot has zero in
        # this column if it was below r.
        ix = active[1:]
        M[ix, j:stop] = (M[ix, j:stop] - M[ix, j, None] * M[r, j:stop]) % p
        pivots.append(j)
    require(len(free) == 2, "Nullity")
    U = np.zeros((n, 2), dtype=np.int64)
    U[free] = np.eye(2, dtype=int)
    for r, j in reversed(list(enumerate(pivots))):
        U[j] = (-M[r] @ U) % p
    V = np.empty_like(U)
    V[order] = U
    a, b, c, d = V[PORTS[:2]].ravel()
    inv = pow(int(a * d - b * c), -1, p) * np.array([[d, -b], [-c, a]]) % p
    V = (V @ inv % p) @ np.array([[-1, -1], [-1, 1]]) % p
    V[V > p // 2] -= p
    require(not (A @ V).any(), "Integer eigenvectors")
    require(np.array_equal(V[PORTS], np.array([[-1, -1], [-1, 1]] * 2)), "Port values")
    return V


if __name__ == "__main__":
    s = Survey(4)
    V = shell(s)
    deg = np.array([s.dual.degree(i) for i in range(len(V))])
    print(V[PORTS + [0, 289]])
    print((V.T * deg) @ V)
