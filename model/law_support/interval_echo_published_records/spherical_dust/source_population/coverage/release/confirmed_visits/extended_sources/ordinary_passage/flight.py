"""Free propagation on the native federation; all four heralded coin labels are unresolved."""

from itertools import product

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply
from model.executable_model import federation

from .contacts import compressed_contact

TIMES = (0, 1, 2, 4, 8)
PARITIES = tuple(product(range(2), repeat=2))


def layout(car):
    a, b = next(
        (a, b)
        for a, b in sorted(tuple(sorted(edge)) for edge in car.seams)
        if a // 12 == 0 and b // 12 != 0
    )

    def inside(port):
        return min(x for x in car.neighbours[port] if x // 12 == port // 12)

    left, right = inside(a), inside(b)
    return ((left, a), (b, right)), left, right


def hamiltonian(car, edges, q, kappa, sector):
    n = car.n
    a, b = np.asarray(car.seams).T
    net = sparse.coo_matrix(
        (np.ones(2 * len(a)), (np.r_[a, b], np.r_[b, a])), shape=(n, n)
    ).tocsr()
    # Native private references add kappa*q²*(6-degree). The remaining 6*kappa*q²
    # is a common phase. Each initially blank contact contributes half its Laplacian.
    base = (sparse.diags(car.degree.astype(float)) - net) / 2
    out = sparse.kron(sparse.eye(4), base, format="csr")
    changes_i = []
    changes_j = []
    values = []
    if sector is not None:
        for site, (edge, parity) in enumerate(zip(edges, sector, strict=True)):
            a, b = sorted(edge)  # native label orientation is ascending port address
            single = compressed_contact(kappa, parity, q)
            blank = np.array([[kappa * q * q + 0.5, -0.5], [-0.5, kappa * q * q + 0.5]])
            block = single - np.kron(np.eye(2), blank)
            for other in (0, 1):
                nodes = []
                for c in range(2):
                    co = (c, other) if site == 0 else (other, c)
                    nodes.extend([n * (2 * co[0] + co[1]) + i for i in (a, b)])
                for i, j in product(range(4), repeat=2):
                    if abs(block[i, j]) > 1e-11:
                        changes_i.append(nodes[i])
                        changes_j.append(nodes[j])
                        values.append(block[i, j])
        out += sparse.coo_matrix(
            (values, (changes_i, changes_j)), shape=out.shape
        ).tocsr()
    return out


def flight(level, kappa):
    car = federation(level)
    edges, start, end = layout(car)
    panels = {}
    for q in (1, 2):
        models = {}
        first_double = None
        for sector in (*PARITIES, None):
            if q == 2 and sector not in (None, (0, 0)):
                # Verify actual whole-board equality; reuse its propagated columns.
                assert first_double is not None
                check = hamiltonian(car, edges, q, kappa, sector) - first_double
                assert check.nnz == 0 or max(abs(check.data)) < 3e-12
                models[sector] = models[(0, 0)]
                continue
            h = hamiltonian(car, edges, q, kappa, sector)
            if q == 2 and sector == (0, 0):
                first_double = h
            v = np.zeros((4 * car.n, 4), complex)
            for j in range(4):
                v[j * car.n + start, j] = 1
            observations = []
            previous = 0
            for t in TIMES:
                if t > previous:
                    v = expm_multiply((-1j * (t - previous)) * h, v)
                previous = t
                prob = (abs(v) ** 2).sum(axis=1).reshape(4, car.n).sum(axis=0) / 4
                assert abs(prob.sum() - 1) < 2e-10
                bins = prob.reshape(car.cells, 12).sum(axis=1)
                # Split the far endpoint from its owner, so no enrollment contributes twice.
                bins[end // 12] -= prob[end]
                row = np.maximum(0, np.r_[bins, prob[end]])
                observations.append(row / row.sum())
            models[sector] = observations
        panels[q] = models
    return (
        dict(
            cells=car.cells,
            ports=car.n,
            edges=[list(e) for e in edges],
            launch=start,
            far_port=end,
            far_owner=end // 12,
        ),
        panels,
    )
