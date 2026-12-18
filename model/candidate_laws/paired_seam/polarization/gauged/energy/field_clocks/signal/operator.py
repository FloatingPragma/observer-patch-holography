"""A circulation basis on a connected group of three faces or the separated control."""

from dataclasses import dataclass
from itertools import chain

import numpy as np
from scipy.sparse import csr_matrix, diags

from ..law import faces


ORDER = 13
DIM = ORDER**3


@dataclass(frozen=True)
class Patch:
    rings: tuple
    neighbours: dict

    def __post_init__(self):
        if (len(self.rings) != 3 or len(set(self.rings)) != 3
                or set(self.neighbours) != set(chain.from_iterable(self.rings))):
            raise ValueError("Need three distinct complete faces")
        used = {}
        for ring in self.rings:
            if len(set(ring)) != len(ring) or len(ring) not in (5, 6):
                raise ValueError("Expected a simple pentagon or hexagon")
            for x, y in zip(ring, ring[1:]+ring[:1], strict=True):
                if (y not in self.neighbours[x] or x not in self.neighbours[y]
                        or (x, y) in used):
                    raise ValueError("Missing or repeated oriented link")
                used[x, y] = ring
        for ring in self.rings:
            if not any((y, x) not in used for x, y in zip(ring, ring[1:]+ring[:1], strict=True)):
                raise ValueError("No direct circulation label")
        for x, row in self.neighbours.items():
            if (len(row) != 3 or len(set(row)) != 3 or x in row or any(
                    y in self.neighbours and x not in self.neighbours[y] for y in row)):
                raise ValueError("Inconsistent home records")

    def book(self, j):
        """First home on the end face outside the centre."""
        return next(x for x in self.rings[j] if x not in self.rings[1])


def layout(net, *, shared=True):
    """Match the face lengths on the two appointments."""
    a, apart, _ = faces(net)
    centre = next(f for f in net.loops if len(f) == 6 and len(set(a).intersection(f)) == 2)
    first = next(j for j in range(6) if centre[j] in a and centre[(j+1) % 6] in a)
    opposite = {centre[(first+3) % 6], centre[(first+4) % 6]}
    c = next(f for f in net.loops if opposite.issubset(f) and f != centre)

    def contacts(left, right):
        return sum(len(set(net.neighbours[x]).intersection(right)) for x in left)

    if not shared:
        length = len(c)
        centre = apart
        c = next(f for f in net.loops if len(f) == length and not contacts(a, f)
                 and contacts(centre, f) == 1)
    if contacts(a, c):
        raise ValueError("The end faces have a direct contact")
    rings = (a, centre, c)
    visits = {x: tuple(map(int, net.neighbours[x])) for f in rings for x in f}
    return Patch(rings, visits)


def shares(patch, prices, magnetic):
    """Electric prices count both directed copies. Each face term is shared equally."""
    if len(prices) != ORDER:
        raise ValueError("Incomplete price table")
    rows = np.arange(DIM)
    labels = np.stack(np.unravel_index(rows, (ORDER,)*3), axis=1)
    currents = {}
    local = {}
    for j, ring in enumerate(patch.rings):
        word = labels[:, j]
        shifted = rows+ORDER**(2-j)*(1-ORDER*(word == ORDER-1))
        u = csr_matrix((np.ones(DIM), (shifted, rows)), shape=(DIM, DIM))
        for x, y in zip(ring, ring[1:]+ring[:1], strict=True):
            currents[x, y] = currents.get((x, y), 0)+word
            currents[y, x] = currents.get((y, x), 0)-word
            local[x] = local.get(x, 0)-magnetic/(2*len(ring))*(u+u.T)
    for x, neighbours in patch.neighbours.items():
        total = sum(currents.get((x, y), 0) for y in neighbours)
        if np.any(total % ORDER):
            raise ArithmeticError("Uncompensated electric charge")
    for (x, _), value in currents.items():
        local[x] += diags(prices[value % ORDER]/2)
    return local


def generator(patch, prices, magnetic, interaction):
    f = shares(patch, prices, magnetic)
    h = sum(f.values())
    for x, a in f.items():
        near = sum(f.get(y, 0) for y in patch.neighbours[x])
        h -= interaction/6*(a @ (near-2*a))
    if np.max(abs((h-h.T).data), initial=0.) > 1e-11:
        raise ArithmeticError("Non-Hermitian projection")
    return h
