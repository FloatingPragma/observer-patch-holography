"""Signed contact swaps with one real electric counterpart for each paid link."""

import numpy as np
from scipy.sparse import coo_matrix

from ....reciprocal_seam.electric import repair_terms, swap_term
from ...dynamics import PHASE_DENOMINATOR, RATE
from ..open_guide import wires
from ..open_guide.words import Book
from .rail import supply


def strict():
    """Both source outcomes must be affordable. R then transfers the offered lower."""
    carrier = supply(1)
    events = []
    for t in repair_terms(6, 0, 0):
        pos = 0 if t.flux == 0 else carrier.move(0, 0, t.flux)
        if pos is None or t.flux**2+carrier.states[pos].cost != carrier.states[0].cost:
            raise ValueError("Missing source outcome")
        events.append(dict(collar=t.collar, accepted=t.right == 5, flux=t.flux, position=pos,
                           chance=float(abs(t.amplitude)**2)))
    moved = swap_term(5, 0, 0)
    if carrier.move(0, 0, moved.flux) != 1:
        raise ValueError("Unpaid offer")
    return events


class Meter:
    """Each electric value is accompanied by a position, with no numerical reserve."""

    def __init__(self, fields, length, offset=0):
        self.rail = supply(length, offset)
        self.fields = fields
        energies = np.array([(3*j-offset)**2 for j in range(length+1)])
        self.positions = np.searchsorted(energies, fields**2)
        self.costs = np.array([s.cost for s in self.rail.states])[self.positions]
        self.total = self.rail.states[0].cost+offset**2
        if np.any(self.costs+fields**2 != self.total):
            raise ValueError("Unbalanced electrostatic account")

    def verify(self, start, end):
        """Check each distinct input and output on the affected edge, in both directions."""
        x, y = self.fields[start], self.fields[end]
        j, k = self.positions[start], self.positions[end]
        if np.any(abs(x-y) != 3):
            raise ValueError("Unexpected charge transfer")
        for a, b, p, q in set(zip(x.tolist(), y.tolist(), j.tolist(), k.tolist())):
            t = swap_term(5, 0, a) if b > a else swap_term(0, 5, a)
            if (t.flux != b or self.rail.move(p, a, b) != q
                    or self.rail.move(q, b, a) != p):
                raise ValueError("Missing matched swap")


def lengths(size, offers):
    """Select the smallest rails spanning every word on the declared booking."""
    peak = 0
    for added in range(offers+1):
        book = Book(size, added, offers)
        spine, _, _ = wires.records(book, added, 0)
        peak = np.maximum(peak, abs(spine).max(axis=0))
    return tuple(int(k)//3 for k in peak)


class Machine:
    def __init__(self, size, added, f, offers=1, *, unplug=None, graded=True, phase=1.,
                 other=None):
        self.assemble(Book(size, added, offers), lengths(size, offers), f, other, unplug,
                      graded, phase)

    def assemble(self, b, capacities, f, other, unplug, graded, phase, held=None):
        if abs(abs(phase)-1) > 1e-12:
            raise ValueError("Bridge phases must have modulus one")
        self.phase = phase
        self.book = b
        self.f = f
        spine, tail, loc = wires.records(b, b.added, 0)
        sites = np.arange(b.contacts) % 2
        biases = np.where(sites, f if other is None else other, f)
        # A matched exterior pair at home and tip leaves the spine fields unchanged.
        tail += np.where(sites, -biases, biases)
        self.spine = [Meter(v, length) for v, length in zip(spine.T, capacities, strict=True)]
        self.tips, self.raw = self.tip_records(tail, biases, sites)
        self.unplug = unplug
        self.prices = sum((x.fields**2 if k == unplug else x.costs+x.fields**2-x.total)
                          for k, x in enumerate(self.spine))
        self.offset = sum(x.total for x in self.spine)
        self.exchanges = []
        self.moves = 0
        self.common = 0.
        for j in range(b.contacts):
            self.contact(2*j, 2*j+1, 1, (-1)**j, (), (j,))
            if j+1 < b.contacts:
                segment = tuple(range(loc[j]+1, loc[j+1]+1))
                if unplug in segment or j == held:
                    continue
                for r in (0, 1):
                    i = 2*j+r
                    sign = (-1)**(j+r+1)
                    if graded:
                        sign *= 1-2*b.occupied[:, i+1]
                    self.contact(i, i+2, sign, 0, segment, (j, j+1) if r else ())
                    self.common += RATE
        self.common += 2*RATE*(b.contacts//2)
        a, c, data = (np.concatenate(z) for z in zip(*self.exchanges))
        self.release = coo_matrix((data, (a, c)), shape=(len(b.words),)*2).tocsr()
        if (self.release-self.release.conjugate().T).nnz:
            raise ValueError("A local comparison has no reverse")

    def tip_records(self, tail, biases, sites):
        meters = [Meter(v, 1, -int(q)) for v, q in zip(tail.T, biases, strict=True)]
        return meters, tail**2-np.where(sites, -3-biases, biases)**2

    def contact(self, i, j, sign, parity, spine, tips):
        """One signed involution at a tip. Average the two equal-seat signs on a bridge."""
        b = self.book
        diff = b.occupied[:, i] != b.occupied[:, j]
        src = np.arange(len(b.words))
        dst = src.copy()
        dst[diff] = b.labels[b.words[diff] ^ (1 << i) ^ (1 << j)]
        if np.any(dst < 0) or not np.array_equal(dst[dst], src):
            raise ValueError("Incomplete occupation orbit")
        for k in spine:
            self.spine[k].verify(src[diff], dst[diff])
        for k in tips:
            self.tips[k].verify(src[diff], dst[diff])
        self.moves += int(sum(diff))//2
        phases = (parity,) if parity else (1, -1)
        self.exchanges.append((src, src, np.full(len(src), RATE)))
        for hand in phases:
            factor = np.where(diff, sign, hand*(1-2*b.occupied[:, i]))
            if not parity and self.phase != 1:
                z = self.phase if hand == 1 else self.phase.conjugate()
                factor = factor*np.where(~diff, 1, np.where(b.occupied[:, i], z, z.conjugate()))
            if max(abs(factor*factor[dst]-1)) > 1e-12:
                raise ValueError("Broken signed involution")
            self.exchanges.append((src, dst, -RATE*factor/len(phases)))

    def electric(self, mask):
        """Only the field price during a hold, relative to each empty contact."""
        if not 0 <= mask < 1 << self.book.contacts:
            raise ValueError("Unknown tip")
        bill = self.prices.copy()
        for j, x in enumerate(self.tips):
            bill += x.costs+x.fields**2-x.total if mask >> j & 1 else self.raw[:, j]
        return bill/PHASE_DENOMINATOR

    def generator(self, mask):
        """Select attached tips before preparation. Remove common prices only."""
        h = self.release.copy()
        h.setdiag(h.diagonal()+self.electric(mask)-self.common)
        return h

    def resource(self):
        return dict(offset=self.offset, common=self.common, moves=self.moves,
                    lengths=[x.rail.length for x in self.spine],
                    holders=sum(len(x.rail.initial) for x in self.spine))
