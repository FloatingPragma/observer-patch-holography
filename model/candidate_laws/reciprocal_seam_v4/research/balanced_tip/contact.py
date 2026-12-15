"""A change at a tip and two ordinary transfers on the same branch."""

from operator import index

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS
from ...dynamics import PHASE_DENOMINATOR, Sector
from ..matched_supply.closed import Closed
from ..matched_supply.rail import Record


def record(t, mirrored, f, port):
    """Solve the tree inwards. Attach fixed stocks by leaf chains. Home has index zero."""
    t, b, f = index(t), index(mirrored), index(f)
    if t not in (0, 1) or b not in (0, 1) or port not in (1, 2, 3, 4):
        raise ValueError("Invalid contact")
    sign = 1-2*b
    stocks = [5*(1-t), 5*t, 5*t, 0, 5*(1-t)]
    parent = [-1, 0, 1, 2, 3]

    def append_chain(owner, labels):
        for label in labels:
            parent.append(owner)
            owner = len(stocks)
            stocks.append(label)

    if b:
        for i in (1, 2, 4):
            append_chain(i, (1, 2, 3))
    append_chain(3, (5,) if b else (1, 2, 3))
    charges = [CHARGE_THIRDS[x] for x in stocks]
    charges[port] -= sign*f
    field = [0]*len(stocks)
    for i in reversed(range(1, len(parent))):
        field[i] = -charges[i]
        charges[parent[i]] += charges[i]
    if charges[0] != -3+3*b-sign*f or max(parent.count(i) for i in range(1, 5)) > 2:
        raise ValueError("Unbalanced contact or too many ports")
    return Record(tuple(stocks), tuple(field[1:]))


class Tip:
    """The first link belongs to the guide. The two outer changes move one extra lower."""

    def __init__(self, bits, mirrored, f, port):
        self.bits = bits
        self.records = tuple(record(t, mirrored, f, port) for t in (0, 1))
        if max(x.cost for x in self.records) > np.iinfo(np.int64).max//6:
            raise OverflowError("Six-contact square sum exceeds the replay range")
        self.squares = np.array([s.fields for s in self.records], dtype=np.int64)**2
        self.delta = self.squares[1]-self.squares[0]
        self.fields = np.array([s.fields[0] for s in self.records])[bits]
        # Independent check on the five mobile positions, with the held charges as exterior.
        start, end = self.records
        edges = [(i, i+1) for i in range(4)]
        s = Sector(edges, dict(enumerate(start.stocks[:5])), start.fields[:4])
        j = 0
        for edge in (0, 3, 2):
            j = s.swaps[edge, j]
        if (s.words[j] != end.stocks[:5] or s.fluxes[j] != end.fields[:4]
                or start.fields[4:] != end.fields[4:]):
            raise ValueError("No matching series of v4 exchanges")

    def verify(self, start, end):
        # The first exchange can also be the tip end of an inter-contact move.
        if np.any(self.bits[start]+self.bits[end] != 1):
            raise ValueError("Accessory did not follow the tip")


class Guide(Closed):
    """Keep the original signed exchanges and spine. Replace all six tip branches."""

    def __init__(self, fields, port=3, *, graded=True):
        self.settings = tuple(fields)
        if len(self.settings) != 6:
            raise ValueError("The joined guide has six contacts")
        self.port = port
        super().__init__(0, 0, graded=graded)

    def tip_records(self, tail, biases, sites):
        tips = [Tip(t, b, f, self.port) for t, b, f in
                zip(self.book.occupied[:, 1::2].T, sites, self.settings, strict=True)]
        return tips, np.column_stack([x.bits*x.delta.sum() for x in tips])

    def electric(self, mask):
        if mask:
            raise ValueError("No additional supply")
        return (self.prices+self.raw.sum(axis=1))/PHASE_DENOMINATOR

    def change(self, other):
        """Absolute work of switching the fixed boundary in each guide word."""
        if not np.array_equal(self.book.words, other.book.words):
            raise ValueError("Different stock lists")
        return sum((b.squares.sum(axis=1)-a.squares.sum(axis=1))[a.bits]
                   for a, b in zip(self.tips, other.tips, strict=True))
