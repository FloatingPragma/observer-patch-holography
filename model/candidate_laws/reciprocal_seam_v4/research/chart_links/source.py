"""A sharp route, two instrument flags and the retained charge turn comparisons."""

from math import cos, pi, sqrt

import numpy as np

from ..charged_words.words import group
from ..flux_turns import junction, turns
from ...dynamics import Sector
from . import graph

ROUNDS = 128


def filters(k=None, hand=1):
    """Retain the two longest waves together, without disclosing their direction."""
    p, b = graph.contacts(k, hand=hand)
    t = sum(2*cos(j*pi/5)*np.linalg.matrix_power(p, j) for j in range(5))/5
    return (graph.I+b)/2, t


def prepare(k=None, hand=1, seat=0):
    """Keep the success and the first refusal of each attempt at either comparison."""
    q, t = filters(k, hand)
    x = graph.I[:, seat]
    no = []
    for instrument in (q, *((t, q)*ROUNDS)):
        y = instrument @ x
        no.append(float(np.linalg.norm(x-y)**2))
        x = y
    weight = float(np.vdot(x, x).real)
    if abs(weight+sum(no)-1) > 1e-10 or weight <= 1e-10:
        raise ValueError("A preparation flag is missing")
    return x/sqrt(weight), dict(kept=weight, rejected=no)


def transfer(x, hole=False):
    """Embed a prepared frame in the two-lift comparison used at the exchange fork."""
    w = group()
    reps = graph.section()[0]
    v = np.zeros(len(w.table), complex)
    v[reps] = x/sqrt(2)
    v[w.table[reps, w.central]] = -x/sqrt(2)
    return v.conj() if hole else v


def crossing(x, y, idle=False):
    """Independent preparations at the two incoming holders. Resolve both path flags."""
    sector = Sector(junction.EDGES, junction.START, (0, 0, 0))
    ports = (group().unit,)*3 if idle else turns.sparse()
    pair = np.outer(transfer(x), transfer(y))
    first, a, _ = junction.arm(sector, junction.CROSS, pair, ports)
    other, b, _ = junction.arm(sector, junction.RETURN, pair, ports)
    if a != b:
        raise ValueError("The charged arms do not have the same prices")
    return float(np.linalg.norm(first-other)**2/4)


def spin(x, j):
    l = graph.generator(j, left=True)
    return float(np.vdot(x, 1j*l @ x).real)


def audit():
    x, prep = prepare()
    p, b = graph.contacts()
    h = graph.price()
    e = np.vdot(x, h @ x).real
    z = np.vdot(x, p @ x)
    return dict(preparation=prep, spin=[spin(x, j) for j in turns.axes()],
                turn=[float(z.real), float(z.imag)], exchange=crossing(x, x),
                distinct=crossing(x, x.conj()), bare=crossing(x, x, True),
                mean=float(e), width=float(np.linalg.norm(h @ x-e*x)),
                bridge=float(np.linalg.norm(b @ x-x)), conjugate=abs(np.vdot(x, x.conj()))**2)
