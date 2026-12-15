"""Account for a guide link by moving one lower on a separate tree of ordinary stocks."""

from dataclasses import dataclass
from functools import lru_cache

from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term


@dataclass(frozen=True)
class Record:
    stocks: tuple
    fields: tuple

    @property
    def cost(self):
        return sum(f*f for f in self.fields)


class Rail:
    """One movable lower, parked compensators, zero exterior and three gateways at most."""

    def __init__(self, length, offset=0):
        if length == 0 and offset == 0:
            # A closed end has no incoming link or supply.
            self.length = 0
            self.edges = self.initial = ()
            self.states = (Record((), ()),)
            return
        if not (1 <= length and -3 <= offset <= 1):
            raise ValueError("Invalid rail")
        self.length = length
        # The outward field before the kth forward transfer is offset - 3k.
        edges = [(i, i+1) for i in range(length)]
        initial = [5]+[0]*length
        for home in range(1, length):
            edges.append((home, len(initial)))
            initial.append(5)
        if offset > 0:
            edges.append((0, len(initial)))
            initial.append(1)
        if offset < 0:
            home = 0
            for label in (5, *range(1, 4+offset)):
                edges.append((home, len(initial)))
                initial.append(label)
                home = len(initial)-1
        home = length
        for j in range(3*length-offset):
            edges.append((home, len(initial)))
            initial.append(j % 3+1)
            home = len(initial)-1
        self.edges = tuple(edges)
        self.initial = tuple(initial)
        if len(edges)+1 != len(initial) or max(sum(i in e for e in edges)
                                               for i in range(len(initial))) > 3:
            raise ValueError("The supply is outside the tree domain")
        self.states = tuple(self.record(k) for k in range(length+1))
        for k, s in enumerate(self.states):
            if s.cost+(3*k-offset)**2 != self.states[0].cost+offset**2:
                raise ValueError("Nonconstant electric account")

    def record(self, position):
        stocks = list(self.initial)
        stocks[0], stocks[position] = stocks[position], stocks[0]
        charges = [CHARGE_THIRDS[i] for i in stocks]
        fields = [0]*len(self.edges)
        for k in reversed(range(len(self.edges))):
            a, b = self.edges[k]
            fields[k] = -charges[b]
            charges[a] += charges[b]
        if charges[0] != 0:
            raise ValueError("An exterior charge is missing")
        return Record(tuple(stocks), tuple(fields))

    def move(self, position, before, after):
        """Read only the two possible adjacent swaps and the two main-link readings."""
        s = self.states[position]
        matches = []
        for e in (position-1, position):
            if not 0 <= e < self.length:
                continue
            term = swap_term(*s.stocks[e:e+2], s.fields[e])
            if term.flux**2+after**2 != s.fields[e]**2+before**2:
                continue
            y, v = list(s.stocks), list(s.fields)
            y[e:e+2] = term.left, term.right
            v[e] = term.flux
            matches.append(self.states.index(Record(tuple(y), tuple(v))))
        if len(matches) > 1:
            raise ValueError("Ambiguous electric match")
        return matches[0] if matches else None


@lru_cache(maxsize=None)
def supply(length, offset=0):
    return Rail(length, offset)


def certify(length, offset=0):
    r = supply(length, offset)
    levels = [(3*i-offset)**2 for i in range(length+1)]
    for k in range(length):
        a, b = 3*k-offset, 3*(k+1)-offset
        if r.move(k, a, b) != k+1 or r.move(k+1, b, a) != k:
            raise ValueError("Missing or irreversible payment")
        if r.move(k, -a, -b) != k+1 or r.move(k+1, -b, -a) != k:
            raise ValueError("A reflected payment differs")
    return dict(levels=levels, prices=[s.cost for s in r.states],
                total=levels[0]+r.states[0].cost, holders=len(r.initial))
