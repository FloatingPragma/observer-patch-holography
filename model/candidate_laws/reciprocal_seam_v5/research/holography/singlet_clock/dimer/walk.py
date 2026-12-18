"""Relative motion of a negative and a vacancy. The reference lets them pass independently."""

from collections import defaultdict
from functools import lru_cache

from flint import acb, arb
import numpy as np
from scipy.sparse import coo_matrix


def angle(theta):
    return acb(0, theta).exp()


def gate(h):
    """Charge on even and odd sites has relative price 0 and 2h, respectively."""
    g = arb.pi()/4
    w = (g*g+h*h).sqrt()
    phase = angle(-g-h)
    a = phase*(w.cos()+acb(0, h*w.sin()/w))
    b = phase*acb(0, g*w.sin()/w)
    d = phase*(w.cos()-acb(0, h*w.sin()/w))
    return ((a, b), (b, d))


class Interior:
    """Two active sets, with equal shares of the other price counts after each set."""

    def __init__(self, period=4, contrast=1):
        self.period = period
        self.h = arb(contrast)/72
        self.negative = gate(self.h)
        self.vacancy = gate(arb(0))
        self.wait = (acb(1), angle(-(period-2)*self.h))
        # Cache only within this calculation and its chosen ball precision.
        self.kernel = lru_cache(maxsize=None)(self._kernel)

    def visit(self, parity, x, y, separate):
        """One matched comparison on the charge at x and vacancy at y."""
        if x == y and not separate:
            # Decoupled auxiliary extension on impossible coincidences.
            yield x, y, angle(-2*self.h*(x % 2))*self.wait[x % 2]
            return
        i = x+(1 if x % 2 == parity else -1)
        j = y+(1 if y % 2 == parity else -1)
        for u in (x, i):
            q = self.negative[u % 2][x % 2]*self.wait[u % 2]
            if i == y and not separate:
                # The whole exchange moves both marks or neither.
                yield u, x+y-u, q
            else:
                for v in (y, j):
                    yield u, v, q*self.vacancy[v % 2][y % 2]

    def _kernel(self, p, r, separate):
        """Relative shift, translation by two-site cells and the corresponding amplitude."""
        values = defaultdict(acb)
        for x, y, a in self.visit(0, p, p+r, separate):
            for u, v, b in self.visit(1, x, y, separate):
                values[u % 2, v-u-r, u//2] += a*b
        return tuple((*key, z) for key, z in values.items())

    def terms(self, p, r, separate=False):
        # Beyond three contacts the two visits cannot touch a common bond.
        return self.kernel(p, r if abs(r) <= 3 else 4+r % 2, separate)

    def entries(self, radius, separate=False):
        """Column compression only. Keep the four possible spill rows on either side."""
        for r in range(-radius, radius+1):
            for p in (0, 1):
                col = 2*(radius+r)+p
                for a, dr, shift, z in self.terms(p, r, separate):
                    yield 2*(radius+r+dr)+a, col, shift, z

    def matrix(self, radius, k=np.pi, derivative=0, separate=False):
        """Finite sections for generating trial vectors. Use full residuals to check them."""
        size = 2*(2*radius+1)
        rows, cols, values = [], [], []
        for i, j, d, z in self.entries(radius, separate):
            if 0 <= i < size:
                rows.append(i)
                cols.append(j)
                phase = (-1)**d if k == np.pi else np.exp(-1j*k*d)
                values.append(complex(z)*phase*(-1j*d)**derivative)
        return coo_matrix((values, (rows, cols)), shape=(size, size)).tocsc()
