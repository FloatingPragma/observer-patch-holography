"""One occupied address with two equal-charge paths and a common electric bill."""

from math import sqrt

import numpy as np
from scipy.sparse import eye, kron

from ...dynamics import PHASE_DENOMINATOR, RATE
from ..charged_ring import frames, spin
from ..internal_charge.contacts import SITES, block, comparison
from . import probe

HADAMARD = np.array([[1., 1.], [1., -1.]])/sqrt(2)


class Guide:
    def __init__(self, tree, *, full=False, terminal=False, wait=1, active=1, phase=None,
                 same=False, unpolarized=False, shared=False, signed=False):
        self.tree = tree
        self.dim = 10 if full else 2
        self.pair, self.moving, squares = probe.sources(
            tree, terminal=terminal, shared=shared, wait=wait, active=active)
        self.price = squares/PHASE_DENOMINATOR
        self.store = tree.bills()[-1]
        self.signed = signed
        self.cost = 0.
        self.same = same
        if same:
            self.pair = (self.pair[0], self.pair[0])
            self.moving = (self.moving[0], self.moving[0])
        # Keep the entering address. Both signs of the order comparison are used.
        def reduced(pair):
            k = probe.contact(pair)
            if np.linalg.norm(k[[1, 3]][:, [0, 2]]) > 1e-12:
                raise ValueError("The order term excites the other end")
            return k[np.ix_([0, 2], [0, 2])]
        self.local = reduced(self.pair)
        self.factor = -reduced(self.moving)[0, 1].real
        if phase is None:
            phase = np.zeros((3, SITES))
        if np.shape(phase) != (3, SITES) or not np.isfinite(phase).all() or not np.isrealobj(phase):
            raise ValueError("Require one real phase per directed booking")
        self.paths = [comparison(i, phase[i], full, not unpolarized) for i in range(3)]
        one = eye(SITES*self.dim, format="csr")
        mix = kron(HADAMARD, one, format="csr")
        h = (self.price+3*RATE)*eye(2*one.shape[0], format="csr")
        if signed:
            # Each route has a quadrature return. At the store use the identity
            # for both histories. Transport itself keeps the complete contrast.
            if shared:
                raise ValueError("Whole-field attenuation is a separate control")
            returns = np.array([probe.quadrature(self.pair, sign) for sign in (1, -1)])
            if np.linalg.norm(returns[:, 1, 0]) > 1e-12:
                raise ValueError("The quadrature excites the other end")
            self.cost = RATE*abs(1+1j)**2/2
            contact = np.array([[3., -3.], [-3., 3.]])+np.diag(returns[:, 0, 0].real)
            self.h = h+RATE*kron(contact, one, format="csr")-RATE*block(sum(self.paths))
        else:
            h += 3*RATE*kron(self.local, one, format="csr")-RATE*self.factor*block(sum(self.paths))
            self.h = mix @ h @ mix
        if full:
            self.h += kron(eye(2*SITES), spin.energy(), format="csr")

    def work(self, columns):
        """Price the launch through both orders and the three directed sign readers."""
        n = columns.shape[1]
        if np.linalg.norm(columns.conj().T @ columns - np.eye(n)) > 1e-10:
            raise ValueError("Use orthogonal normalized columns")
        a, b = columns.reshape(2, -1)
        x, y = (a, b) if self.signed else HADAMARD @ np.stack([a, b])

        def cost(pair, z):
            u, v = (a[:, :1] for a in pair)
            return RATE*(np.linalg.norm(u*x-v*z)**2 + np.linalg.norm(v*x-u*z)**2)/2

        if self.signed:
            u, v = (z[:, :1] for z in self.pair)
            price = RATE*(np.linalg.norm((u+1j*v)*x)**2+np.linalg.norm((u-1j*v)*y)**2)/2
            price += 3*RATE*np.linalg.norm(x-y)**2
            directed = [RATE*np.linalg.norm(x-(p @ y.reshape(-1, n)).ravel())**2
                        for p in self.paths]
        else:
            price = 3*cost(self.pair, y)
            directed = [cost(self.moving, (p @ y.reshape(-1, n)).ravel()) for p in self.paths]
        internal = 0.
        if self.dim == 10:
            codes = columns.reshape(-1, 10, n).transpose(1, 0, 2).reshape(10, -1)
            internal = sum(RATE*np.linalg.norm(codes+frames.vertex(j) @ codes)**2/2
                           for j in range(12))
        return np.array([n*self.price, price, *directed, internal])
