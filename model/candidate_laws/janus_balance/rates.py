"""One private native axis test and a finite ticket table for five homes."""

from functools import cache

from ..janus import law as janus
from .exact import ROOT
from .four import PORTS


# Each row gives the counts of unconditional and alignment-dependent tickets.
# The seven rows give two possible components for 00, four for a mixed pair
# (the orientation uses a fresh fair sign) and one for 11.
TICKETS = ((14, 18), (5, 8), (10, 10), (4, 6), (1, 4), (4, 0), (4, 6))
COUNT = sum(a+b for a, b in TICKETS)
SIGNS = (-1, 1)


def selector(rng):
    while True:
        t = rng.randrange(COUNT)
        for k, (a, b) in enumerate(TICKETS):
            if t < a:
                return k
            if t < a+b:
                axis, _ = janus.exact_pole(0, iter(lambda: rng.getrandbits(64), None))
                if janus.aligned(0, axis):
                    return k
                break
            t -= a+b


def flags(k, side):
    if k < 2:
        return 0
    if k == 6:
        return 3
    return 1 if side > 0 else 2


def axial(axis, sign, coin):
    # The unscored component is fair. None means a neutral opposite pair.
    if axis is None:
        return 0 if coin > 0 else 3
    port = [0, 0, 0]
    port[axis] = sign
    port[(axis-1) % 3] = coin
    return PORTS.index(tuple(port))


def side(flag, outer, inner, coin):
    if flag == 0:
        return axial(1, inner, coin)
    return PORTS.index((outer, 0, outer*inner))


def middle(k, pair, i, j, coin):
    if k < 2:
        # The larger projection switches sides when the product sign flips.
        axis = int(i == j) ^ k
        return axial(axis, (i, j)[axis], coin)
    if k in (5, 6):
        return axial(None, 1, coin)
    if k == 4:
        return axial(2, (-1 if pair == 1 else 1)*i*j, coin)
    axis = int(pair == 2) ^ (k-2)
    signs = (i, i) if pair == 1 else (-j, j)
    return axial(axis, signs[axis], coin)


@cache
def exact_weights():
    aligned = (ROOT-1)/4
    masses = [a+b*aligned for a, b in TICKETS]
    return tuple(m/sum(masses) for m in masses)
