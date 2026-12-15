"""Compare the ordered gateway record with appending one crossing."""

from functools import lru_cache
from operator import index

import numpy as np

from ...dynamics import RATE, WORK_PER_PHASE, Sector
from ..charged_words.words import group


def axes():
    w = group()
    return w.first, w.second, w.third


def sparse():
    """Keep just one noncommuting pair at a trivalent holder."""
    w = group()
    return w.unit, w.first, w.second


def multiply(sequence):
    w = group()
    value = w.unit
    for j in sequence:
        value = w.table[value, j]
    return int(value)


def frame(f, ports):
    """The signed product in slot order. All three half turns have order four."""
    return multiply(a for x, a in zip(f, ports, strict=True) for _ in range(index(x) % 4))


@lru_cache(maxsize=4096)
def difference(f, ports, slot, change):
    """Return a chart command. Only the addressed holder and its peers are involved."""
    w = group()
    after = list(f)
    after[slot] += change
    appended = multiply((frame(f, ports), *([ports[slot]]*(change % 4))))
    registered = frame(after, ports)
    inverse = int(np.flatnonzero(w.table[registered] == w.unit)[0])
    result = int(w.table[inverse, appended])
    if result not in (w.unit, w.central):
        raise ValueError("Unmatched port permutations")
    return result


def star(s, owner, k, row, ports):
    edges = [i for i, e in enumerate(s.edges) if owner in e]
    f = tuple((1 if s.edges[j][0] == owner else -1)*row[j] for j in edges)
    return f, tuple(ports[:len(f)]), edges.index(k)


def command(s, k, source, ports):
    """Include the opposite crossing from the other end of the edge."""
    start = s.fluxes[source]
    end = s.fluxes[s.swaps[k, source]]
    delta = end[k]-start[k]
    return multiply(difference(*star(s, v, k, start, ports), sign*delta)
                    for sign, v in zip((1, -1), s.edges[k], strict=True))


class Release(Sector):
    """Restriction to common central parity on each odd-charge address fibre."""

    def __init__(self, edges, labels, flux, *, odd=True, ports=None):
        if type(odd) is not bool:
            raise ValueError("Use a definite central parity")
        self.ports = sparse() if ports is None else tuple(ports)
        if len(self.ports) != 3 or not set(self.ports) <= {group().unit, *axes()}:
            raise ValueError("Use three idle or half-turn bookings")
        super().__init__(edges, labels, flux)
        w = group()
        self.commands = np.array([[command(self, k, i, self.ports)
                                   for i in range(len(self.words))]
                                  for k in range(len(self.edges))])
        self.weights = np.where((self.commands == w.central) & odd, -1, 1)
        if not np.all(np.take_along_axis(self.commands, self.swaps, 1) == self.commands):
            raise ValueError("The reverse booking does not restore the chart")

    def exchange(self, k):
        return np.eye(len(self.words))[self.swaps[k]]*self.weights[k, :, None]

    def _generator(self, active):
        # The parent prices every field, including the inactive ones.
        h = super()._generator(active)
        for k in active:
            h[np.arange(len(self.words)), self.swaps[k]] += RATE*(1-self.weights[k])
        return h

    def work(self, v, active):
        signs = [float(np.vdot(v, self.weights[k]*v[self.swaps[k]]).real) for k in active]
        field = WORK_PER_PHASE*float(np.vdot(v, v*self.electric).real)
        contact = WORK_PER_PHASE*RATE*sum(1-x for x in signs)
        return dict(field=field, swap_means=signs, exchange=contact, total=field+contact)
