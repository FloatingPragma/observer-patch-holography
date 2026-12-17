"""Relate the sealed ordering of a path to two successive sets of disjoint links."""

from functools import lru_cache

import numpy as np
from scipy.sparse import csr_matrix

from .guides import placements


def rotations(slots):
    """Cycle sources to the end until the even contacts precede the odd ones."""
    goes_first = np.diff(slots) > 0
    target = np.arange(len(slots)-1) % 2 == 0
    # Each reversal costs one excess rotation on the earlier of the two links.
    left = np.r_[0, np.cumsum(target.astype(int)-goes_first)]
    left -= min(left)
    order = np.argsort(slots).tolist()
    sequence = []
    while np.any(left):
        seen = set()
        for i in order:
            if left[i] and seen.isdisjoint([i-1, i+1]):
                order.remove(i)
                order.append(i)
                sequence.append(i)
                left[i] -= 1
                break
            seen.add(i)
        else:
            raise ValueError("Inconsistent orientation")
    assert np.array_equal(np.diff(np.argsort(order)) > 0, target)
    return sequence


class Chart:
    """Apply the change to input and reader. Each column is a distinct preparation."""

    def __init__(self, release, guide):
        self.release = release
        self.period = len(guide.groups)
        slots = np.empty(release.n-1, int)
        for k, group in enumerate(guide.groups):
            slots[list(group)] = k
        self.slots = slots
        self.canonical = self.period/2*(np.arange(len(slots)) % 2)
        self.sequence = rotations(slots)
        self.x, self.y = placements(release.n)
        self.delta = release.contrast*(-1.)**np.arange(len(slots))/36
        self.letter = lru_cache(maxsize=None)(self._letter)

    def phase(self, slots):
        return np.exp(-1j*np.r_[0., np.cumsum(self.delta*slots)])[self.x, None]

    def _letter(self, i):
        """Exchange once on i, with all remaining prices for this cut paid afterwards."""
        u = self.release
        x, y = self.x, self.y
        xx = np.where((x == i) | (x == i+1), 2*i+1-x, x)
        yy = np.where((y == i) | (y == i+1), 2*i+1-y, y)
        row = np.searchsorted(x*u.n+y, xx*u.n+yy)
        col = np.arange(len(x))
        hold = np.exp(-1j*self.delta[i]*(x > i))
        moving = np.zeros(len(x), complex)
        for p in (0, 1):
            charge = x == i+p
            vacancy = (x == xx) & (y == i+p)
            hold[charge], moving[charge] = u.single[i][[p, 1-p], p, None]*hold[charge]
            hold[vacancy], moving[vacancy] = u.vacancy[[p, 1-p], p, None]*hold[vacancy]
        out = csr_matrix((np.r_[hold, moving], (np.r_[col, row], np.tile(col, 2))),
                         shape=(len(x), len(x)))
        out.eliminate_zeros()
        extra = np.exp(-1j*self.delta[i]*(x > i)*(self.period-1))
        return out.multiply(extra[:, None]).tocsr()

    def to_split(self, v):
        out = self.phase(self.slots)*v
        for i in self.sequence:
            out = self.letter(i) @ out
        return out*self.phase(self.canonical).conj()

    def to_sealed(self, v):
        out = self.phase(self.canonical)*v
        for i in reversed(self.sequence):
            out = self.letter(i).conj().T @ out
        return out*self.phase(self.slots).conj()

    def split(self):
        """Finite two-set comparison, with the price at the left endpoint removed."""
        u = self.release
        extra = np.exp(-1j*(self.period-2)*u.contrast*(self.x % 2)/72)
        for p in (0, 1):
            gate = u.layer(range(p, u.n-1, 2))
            yield gate.multiply((extra/u.base)[:, None]).tocsr()
