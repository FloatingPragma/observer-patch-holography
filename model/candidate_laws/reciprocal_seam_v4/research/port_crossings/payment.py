"""Trade the tip work for two reversible meter positions. Return the meter coherently."""

from itertools import permutations, product

import numpy as np

from ...dynamics import PHASE_DENOMINATOR
from ..matched_supply import rail
from . import transport

TIP = np.arange(24)//12
VISITS = 6
SLOTS = 6


def feeds():
    """Two admitted sources join a trunk, then split to A,B and C,H respectively."""
    lengths = (1, 1, 2, 2, 2, 1, 1, 1, 1)
    supplies = [rail.supply(j) for j in lengths]
    fields = {}
    for word in product((0, 1), repeat=6):
        x, y, a, b, c, h = word
        if x+y != a+b+c+h:
            continue
        readings = (x, y, x+y, a+b, c+h, a, b, c, h)
        if any(f > end for f, end in zip(readings, lengths, strict=True)):
            raise ValueError("Exceeded the feed reserve")
        fields[word] = readings
    bills = {sum(9*f*f+s.states[f].cost for s, f in zip(supplies, row, strict=True))
             for row in fields.values()}
    if len(bills) != 1:
        raise ValueError("An uncompensated field changes the price")
    moves = 0
    for start, end in permutations(fields, 2):
        if sum(i != j for i, j in zip(start, end, strict=True)) != 2:
            continue
        for r, f, g in zip(supplies, fields[start], fields[end], strict=True):
            if f != g and any(r.move(f, sign*f, sign*g) != g for sign in (-3, 3)):
                raise ValueError("Missing or irreversible feed payment")
        moves += 1
    return dict(words=len(fields), moves=moves, price=bills.pop(),
                holders=sum(len(r.initial) for r in supplies))


def duration():
    """One alignment window and a fixed number of windows per crossing."""
    length = max(len(list(transport.schedule(p))) for f in transport.frames() for p in f)
    return 2*length*(1+SLOTS*VISITS)+2*VISITS


def storage():
    """Two rails start with each movable lower at the cheaper end."""
    a, b = rail.supply(1).states
    return np.array([sum(r.cost-b.cost for r in (a,)*k+(b,)*(2-k))
                     for k in range(3)])/PHASE_DENOMINATOR


def wrap(paths, *, echo=True):
    """Keep the meter at its loaded value through both arms and reverse the loading.

    The k-dependent diagonal is separable at the output since the command preserves
    the total number of tips at its boundaries and the meter has evenly spaced levels.
    """
    t = duration()
    e = storage()
    if np.max(abs(e-e[1]*np.arange(3))) > 1e-12:
        raise ValueError("Nonadditive meter")
    phase = np.exp(-1j*t*e[TIP])
    if echo:
        phase *= np.exp(-1j*t*e[1-TIP])

    def close(path):
        for op in (path.first, path.second):
            if np.linalg.norm((TIP[:, None]-TIP)*op) > 1e-10:
                raise ValueError("Unable to erase the work meter")
        return type(path)(phase[:, None]*path.first, phase[:, None]*path.second, path.moved)

    return tuple(map(close, paths))


def prices(x, y):
    """Before recombination, including the meter stored on both outcomes."""
    p, q = (float(np.linalg.norm(z[12:])**2) for z in (x, y))
    weights = [(1-p)*(1-q), p*(1-q)+(1-p)*q, p*q]
    price = float(storage() @ weights)
    flip = float(storage()[2]-2*price)
    return dict(levels=weights, loaded=price, tip_supply=-price, unload=-price,
                restore=price, echo_start=flip, echo_end=-flip)


def marked(rho):
    """Keep a distinct copy of total tip count. Tracing B sets its two indices equal."""
    return (TIP[:, None] == TIP)*rho
