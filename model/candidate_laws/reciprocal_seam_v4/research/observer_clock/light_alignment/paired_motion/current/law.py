"""Recombine the three first moments, preserving the unused records and the hold."""

import numpy as np
from scipy.sparse import bmat, coo_matrix, diags, kron, vstack

from ...interchange.fork import AXES, I
from .. import charge


class Current:
    """The two placements are ordered in blocks. Link phases are forward phases."""

    def __init__(self, data, price, wall=False):
        self.wall = wall
        self.x = data.positions
        self.n = len(self.x)
        self.w = charge.rates(data, "relay")
        self.price = np.asarray(price)
        if self.price.shape != (self.n,) or np.min(self.price) < 0:
            raise ValueError("Check holding price")
        i, j = data.edges.T
        self.a, self.b = np.r_[i, j], np.r_[j, i]
        d = self.x[self.b]-self.x[self.a]
        self.weight = np.tile(self.w, 2)
        full = np.bincount(self.a, minlength=self.n) == 16
        if not full.any():
            raise ValueError("Missing complete neighbourhood")
        # Every site must fit inside the same calibrated stencil.
        template = np.flatnonzero(self.a == np.flatnonzero(full)[0])
        comparison = np.column_stack((d, self.weight))
        _, labels, ranks = np.unique(np.round(comparison, 10), axis=0, return_index=True,
                                     return_inverse=True)
        self.out = 16*self.a+ranks.ravel()
        if (len(labels) != 16 or len(np.unique(self.out)) != len(self.a)
                or len(np.unique(self.x, axis=0)) != self.n):
            raise ValueError("Directions or weights outside the calibration")
        self.stencil = comparison[labels]
        self.total = self.weight[template].sum()
        moment = d[template].T @ (self.weight[template, None]*d[template])
        self.c = np.trace(moment)/3
        np.testing.assert_allclose(moment, self.c*np.eye(3), atol=1e-12, rtol=0)
        self.d = d
        self.scale = self.weight/np.sqrt(2*self.c)

    def directed(self, phase):
        if phase is None:
            return np.ones(len(self.a))
        if np.shape(phase) != self.w.shape or not np.isrealobj(phase):
            raise ValueError("Need one real phase per paired edge")
        return np.exp(-1j*np.r_[phase, -phase])

    def area(self, origin):
        x = self.x-origin
        m = len(self.w)
        return np.cross(x[self.a[:m]], x[self.b[:m]])/2

    def rows(self, phase=None, tangent=False):
        """Scalar work operator and three first moments with one row per booking."""
        link = -1j*np.r_[phase, -phase] if tangent else self.directed(phase)

        def difference(weight):
            transfer = coo_matrix((weight*link, (self.a, self.b)), shape=(self.n, self.n))
            if tangent:
                return -transfer.tocsr()
            return (diags(np.bincount(self.a, weight, minlength=self.n))-transfer).tocsr()

        scalar = difference(self.weight)
        if not tangent:
            scalar += diags(self.price)
        current = [difference(self.scale*s) for s in self.d.T]
        if self.wall and not tangent:
            scalar.setdiag(self.price+self.total)
            for value in current:
                value.setdiag(0.)
        return scalar, current

    def operator(self, phase=None, separated=False, tangent=False):
        if tangent and (np.shape(phase) != self.w.shape or not np.isrealobj(phase)):
            raise ValueError("Missing circulation derivative")
        scalar, moments = self.rows(phase, tangent)
        if separated:
            return kron(I, scalar, format="csr")
        if tangent:
            _, base = self.rows()
        changes = []
        for j, k in ((1, 2), (2, 0), (0, 1)):
            if tangent:
                product = moments[j].conj().T @ base[k]+base[j].T @ moments[k]
            else:
                product = moments[j].conj().T @ moments[k]
            changes.append(1j*(product-product.conj().T))
        x, y, z = changes
        return bmat([[scalar+z, x-1j*y], [x+1j*y, scalar-z]], format="csr")

    def instrument(self, phase=None):
        """Direct rectangular detector, independent of the commutator expansion."""
        k = np.arange(16*self.n)
        w = np.tile(self.stencil[:, 3], self.n)
        scale = np.sqrt(w/2)
        missing = np.ones(len(k), bool)
        missing[self.out] = False
        self_rows = k if self.wall else self.out
        directed = self.directed(phase)
        values = np.r_[scale[self_rows], -scale[self.out]*directed]
        rows = np.r_[self_rows, self.out]
        columns = np.r_[self_rows//16, self.b]
        difference = coo_matrix((values, (rows, columns)), shape=(len(k), self.n)).tocsr()
        q = [coo_matrix((np.sqrt(w/self.c)*np.tile(s, self.n), (k//16, k)),
                        shape=(self.n, len(k))).tocsr() for s in self.stencil[:, :3].T]
        moments = [axis @ difference for axis in q]
        residual = difference-sum(axis.T @ d for axis, d in zip(q, moments))
        rows = [diags(np.sqrt(self.price)), residual]
        if self.wall:
            # The other half bill has no return amplitude from the exterior.
            rows.append(diags(np.sqrt((missing*w).reshape(self.n, 16).sum(axis=1)/2)))
        rest = vstack(rows, format="csr")
        combined = sum(kron(axis, row, format="csr") for axis, row in zip(AXES, moments))
        return vstack([kron(I, rest), combined], format="csr")
