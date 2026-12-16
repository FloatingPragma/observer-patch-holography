"""Active orbitals at paired reports. Every attempted direction has an inverse."""

from dataclasses import dataclass

import numpy as np
from scipy.sparse import bmat, coo_matrix, eye
from scipy.sparse.csgraph import connected_components

from ...interchange.fork import AXES, I
from .. import charge


@dataclass
class Ports:
    reports: np.ndarray
    positions: np.ndarray
    directions: np.ndarray
    weights: np.ndarray
    targets: np.ndarray

    @property
    def limit(self):
        return float(self.weights.sum())

    def packet(self, report, tag=0, face=0):
        n = len(self.reports)
        at, = np.flatnonzero(self.reports == report)
        v = np.zeros(4*n, complex)
        v[(2*tag+face)*n+at] = 1
        return v

    def operator(self, coherent=True, reflect=True):
        """Q from the negative rail to the positive rail, tag blocks outermost."""
        n = len(self.reports)
        count = len(self.targets)
        i = np.repeat(np.arange(count), len(self.weights))
        j = self.targets.ravel()
        if not reflect:
            j = np.where(i//n == j//n, j, i)
        p = self.weights[:, None, None]*(I + coherent*np.einsum(
            "ia,abc->ibc", self.directions, AXES))/2

        def block(a, b):
            values = np.tile(p[:, a, b], count)
            matrix = coo_matrix((values, (i, j)), shape=(count, count)).tocsr()
            return p[:, a, b].sum()*eye(count, format="csr")-matrix

        return bmat([[block(a, b) for b in range(2)] for a in range(2)], format="csr")

    def census(self):
        n = len(self.reports)
        same = self.targets[:n] < n
        i, k = np.nonzero(same)
        moves = self.directions[k]
        gram = moves.T @ (self.weights[k, None]*moves)/n
        return dict(bookings=n, links=int(len(i)//2), limit=self.limit,
                    complete=int(same.all(axis=1).sum()), missing=int((~same).sum()),
                    gram=gram, first=int(self.reports[0]))


def build(data, optical):
    """Use just one reconstruction per call, rounding to its calibrated grid."""
    step = np.array([np.sqrt(3), 1., 1.])/2
    measured = data.optics if optical else data.positions
    labels = np.rint(measured/step).astype(int)
    np.testing.assert_allclose(measured, labels*step, rtol=0, atol=1e-8)
    n = len(labels)
    i, j = data.edges.T
    weights = charge.rates(data, "relay")
    d = labels[j]-labels[i]
    values, codes = np.unique(np.vstack((d, -d)), axis=0, return_inverse=True)
    codes = codes.ravel()
    if len(values) != 16 or len(np.unique(labels, axis=0)) != n:
        raise ValueError("Check the two-surface chart")
    directions = values*step
    np.testing.assert_array_equal(values, -values[::-1])
    if np.max(np.linalg.norm(directions, axis=1)) > 1+1e-12:
        raise ValueError("A directional effect is outside the positive range")
    w = np.zeros(16)
    w[codes] = np.tile(weights, 2)
    if not np.all(w[codes] == np.tile(weights, 2)) or not np.all(w > 0):
        raise ValueError("An attempted step needs a definite positive cost")
    # The second bank uses opposite directions. A missing step changes copy only.
    targets = np.tile(np.r_[n:2*n, :n][:, None], (1, 16))
    a, b = np.r_[i, j], np.r_[j, i]
    targets[a, codes] = b
    targets[b+n, codes] = a+n
    origin = np.arange(2*n)
    for k, v in enumerate(values):
        reverse, = np.flatnonzero((values == -v).all(axis=1))
        if not np.array_equal(targets[targets[:, k], reverse], origin):
            raise ValueError("Missing reciprocal port")
    if np.sum(targets[:n] < n) != 2*len(i):
        raise ValueError("Repeated port")
    graph = coo_matrix((np.ones(targets.size),
                        (np.repeat(origin, 16), targets.ravel())), shape=(2*n, 2*n))
    if connected_components(graph, directed=False, return_labels=False) != 1:
        raise ValueError("Additional constant modes")
    return Ports(data.reports, labels*step, directions, w, targets)


def hamiltonian(q, prices):
    unit = eye(q.shape[0], format="csr")
    return bmat([[prices[0]*unit, q.conj().T], [q, prices[1]*unit]], format="csr")


def boundary(ports):
    n = len(ports.targets)
    u = np.r_[np.ones(n), np.zeros(n)]/np.sqrt(n)
    out = {}
    for mode in (False, True):
        q = ports.operator(reflect=mode)
        out["return" if mode else "idle"] = [np.linalg.norm(q @ u), np.linalg.norm(q.conj().T @ u)]
    return out
