"""One registered contact and one field-only interval, booked in either order."""

from functools import lru_cache
from math import sin, sqrt

import numpy as np

from ...dynamics import PHASE_DENOMINATOR, RATE, Sector


@lru_cache(maxsize=64)
def histories(stock, outward, wait=1, active=1, meter=None):
    """Output coordinates include the changed electric reading on a transfer."""
    edge = Sector([(0, 1)], {0: stock, 1: 0}, [outward])
    u = np.column_stack([edge.evolve(active, w) for w in np.eye(2)])
    price = edge.electric if meter is None else np.array(meter)/PHASE_DENOMINATOR
    v = np.diag(np.exp(-1j*wait*price))
    return v @ u, u @ v


def contact(pair, *, same=False, both=True):
    """Price the complete signed differences. No calibration from a desired line."""
    a, b = pair
    if same:
        b = a
    ab = np.column_stack([a, -b])
    ba = np.column_stack([b, -a])
    if not both:
        return ab.conj().T @ ab
    return (ab.conj().T @ ab + ba.conj().T @ ba)/2


def signs(pair):
    """Two records per output. Columns are sum and difference flags."""
    a, b = (x[:, 0] for x in pair)
    return abs(np.column_stack([a+b, a-b]))**2/4


def quadrature(pair, sign, *, mark=True):
    """Compare reversed orders at opposite right angles on the two routes."""
    a, b = pair
    z = np.diag([1, -1]) if mark else np.eye(2)
    m = a+1j*sign*b @ z
    return m.conj().T @ m/2


def ports(pair):
    """Joint charge arrival and the two quadrature flags."""
    a, b = (x[:, 0] for x in pair)
    return abs(np.column_stack([a+1j*b, a-1j*b]))**2/4


def exact_loss(step, wait=1, active=1):
    """Independent two-by-two evaluation from the change of electric price."""
    w = sqrt(RATE**2+(step/2)**2)
    return 2*(RATE*sin(active*w)*sin(wait*step/2)/w)**2


def sources(tree, *, terminal=False, shared=False, wait=1, active=1):
    """Align at x. Visit the edge at x and price the edge at y, in both orders."""
    stops = tree.tips if terminal else tree.inlets
    incoming = tuple((x, next(j for j in tree.graph[x] if j < x)) for x in stops)
    indices = [tree.edges.index(edge[::-1]) for edge in incoming]
    bills, pairs = [], {}
    seen = set()
    start = tree.flux()
    for stop, parent in incoming:
        tree.move(tree.a, stop)
        e = int(tree.field.read(stop, parent))
        here = tree.flux()
        tree.swap(stop, parent)
        away = tree.flux()
        tree.move(parent, tree.a)
        bills.append(here @ here)
        # Include every y, even the cases where two last edges share a parent.
        for other, j in zip(stops, indices, strict=True):
            if shared:
                meter = (here @ here, away @ away)
            else:
                meter = (here[j]**2, away[j]**2)
            key = stop == other
            signature = (key, e, meter)
            if signature in seen:
                continue
            seen.add(signature)
            u, v = histories(tree.stock, e, wait, active, meter)
            a, b = pairs.setdefault(key, (u, v))
            if np.linalg.norm(a.conj().T @ b-u.conj().T @ v) > 1e-12:
                raise ValueError("Inhomogeneous order response")
    if not np.array_equal(start, tree.flux()):
        raise ValueError("The source did not return")
    if len(set(bills)) != 1:
        raise ValueError("This chart requires identical terminal bills")
    return pairs[True], pairs[False], bills[0]
