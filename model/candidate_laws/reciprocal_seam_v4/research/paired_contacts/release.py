"""Two live vacancy exchanges and six coherent path comparisons per patch."""

from math import sqrt

import numpy as np
from scipy.sparse import diags, eye, kron

from ...dynamics import RATE
from ..charged_ring import frames, spin
from ..internal_charge.contacts import SITES, comparison, port
from .source import prices

I = np.eye(2)
X = np.array([[0., 1.], [1., 0.]])
Y = np.array([[0., -1j], [1j, 0.]])
Z = np.diag([1., -1.])
EVEN, ODD = np.array([[1., 1.], [1., -1.]])/sqrt(2)


def exchange(local, control, v):
    """Split by the second exchange sign and measure the real part of the return."""
    ident = np.eye(len(control))
    a = kron(local @ (ident-control)/2, v, format="csr")
    b = kron(local @ (ident+control)/2, v.getH(), format="csr")
    u = a+b
    return (u+u.getH())/2


class Release:
    def __init__(self, *, stock=5, lead=0, bias=0, fork=False, full=False, phase=None,
                 lower=Y, mark=True, polar=True, neutral=RATE):
        self.stock, self.full, self.fork = stock, full, fork
        self.dim = 10 if full else 2
        fields, self.stores, self.q = prices(stock, lead, bias, fork)
        self.fields, self.neutral = np.asarray(fields), neutral
        n = SITES*self.dim
        if phase is None:
            phase = np.zeros((3, SITES))
        if (np.shape(phase) != (3, SITES) or not np.isrealobj(phase)
                or not np.all(np.isfinite(phase))):
            raise ValueError("Require one real phase per directed path")
        lower = np.asarray(lower)
        if (lower.shape != I.shape or np.linalg.norm(lower-lower.conj().T) > 1e-12
                or not np.all(np.isfinite(lower)) or np.linalg.norm(lower @ lower-I) > 1e-12
                or not np.isfinite(neutral) or neutral < 0):
            raise ValueError("Use a signed involution and nonnegative neutral gain")
        one = eye(n, format="csr")
        local = np.kron(lower, Z if mark else I)
        control = np.kron(I, X)
        self.paths = [exchange(local, control, one)]*3 + [
            exchange(local, control, comparison(i, phase[i], full, polar)) for i in range(3)]
        self.first = kron(np.kron(X, I), one, format="csr")
        self.second = kron(np.kron(I, X), one, format="csr")
        self.h = diags(np.repeat(self.fields+7*RATE+neutral, 2*n))
        self.h -= RATE*(self.first + sum(self.paths)) + neutral*self.second
        if full:
            self.h += kron(eye(4*SITES), spin.energy(), format="csr")

    def work(self, v):
        """One field survey, two exchange signs, six path signs and fixed-charge turns."""
        if np.linalg.norm(v.conj().T @ v-np.eye(v.shape[1])) > 1e-10:
            raise ValueError("Require orthonormal inputs")

        def price(u):
            return v.shape[1]-np.vdot(v, u @ v).real

        field = self.fields @ (abs(v.reshape(2, -1))**2).sum(axis=1)
        route = 0.
        if self.full:
            z = v.reshape(-1, 10, v.shape[1]).transpose(1, 0, 2).reshape(10, -1)
            route = sum(RATE*np.linalg.norm(z+frames.vertex(j) @ z)**2/2 for j in range(12))
        return np.array([field, RATE*price(self.first), self.neutral*price(self.second),
                         *(RATE*price(t) for t in self.paths), route])


def pair(angle, heavy=False):
    """Two columns set by the signed calibration angle and the upper exchange parity."""
    c, s = np.cos(angle), np.sin(angle)
    u, v = (ODD, EVEN) if heavy else (EVEN, ODD)
    return np.column_stack([np.kron([c, -s], u), 1j*np.kron([s, c], v)])


def lift(code, v):
    """Attach the four physical placements without replacing the spin input."""
    a, b = v.reshape(2, -1)
    return (code @ np.stack([a, b])).reshape(-1, v.shape[1])


def detector(s, q, angle, heavy=False):
    return lift(pair(angle, heavy), port(q, s.full))
