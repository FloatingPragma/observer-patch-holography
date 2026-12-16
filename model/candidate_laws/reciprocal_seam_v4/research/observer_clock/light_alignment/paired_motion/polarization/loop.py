"""Choice of winding on a balanced four-link return, with all seats active."""

from itertools import product

import numpy as np
from scipy.sparse.csgraph import connected_components

from . import supply, transport

UNIT = supply.dynamics.PHASE_DENOMINATOR


def fields(p):
    return (-p, p-3)


def baseline(p):
    return sum(k*k for k in (*fields(p), p-1, 2-p))


def selection():
    # Test the central alternatives and both first excluded steps by full
    # native deliveries. The convex tail and the sign proof cover the rest.
    records = {p: supply.controls(fields(p)) for p in (0, 1, 2, 3)}
    fixed = {row["initial"]-2*baseline(p) for p, row in records.items()}
    if len(fixed) != 1:
        raise ValueError("A compensator depends on the circulating field")
    for p in (0, 3):
        excess = baseline(p)-baseline(1)
        if excess <= max(abs(supply.bill(a)-supply.bill(b))
                         for a, b in zip(fields(p), fields(1 if p == 0 else 2), strict=True)):
            raise ValueError("Recheck clipping")
    candidates = [p for p in records if baseline(p) == min(map(baseline, records))]
    # Name the populated uniform mode A. The mirror has the opposite convention.
    selected, = (p for p in candidates if supply.bill(-p) < 0)
    return dict(records=records, tied=candidates, selected=selected, bias=fields(selected))


def components(q):
    # For equal diagonal signs to commute with Q they must agree across
    # this undirected support. Drop tiny entries to test a strict subgraph.
    sub = q.copy()
    sub.data = np.asarray(np.abs(q.data) > 1e-8, int)
    sub.eliminate_zeros()
    return int(connected_components(sub, directed=False, return_labels=False))


def three():
    """Directional patch for exhaustive winding trials. A separate small release."""
    d = np.array([[0, .5, .5], [0, -.5, -.5], [1., 0, 0], [-1., 0, 0]])
    # Three sites with an end at each of two directions from the centre.
    targets = np.tile(np.array([3, 4, 5, 0, 1, 2])[:, None], (1, 4))
    for j, k in ((1, 0), (2, 2)):
        targets[0, k], targets[j, k+1] = j, 0
        targets[3, k+1], targets[j+3, k] = j+3, 3
    return transport.Ports(np.arange(3), np.array([d[0]*0, d[0], d[2]]), d,
                           supply.dynamics.RATE*np.array([3, 3, 1, 1])/16, targets)


def exhaustive(q):
    """Enumerate sign choices and sum occupied levels, without pinching."""
    n = q.shape[0]
    if n > 12:
        raise ValueError("Use a small control")
    h = transport.hamiltonian(q, (0, 0)).toarray()
    position = np.arange(2*n)
    prices = []
    for p in product((1, 2), repeat=n):
        d = np.array([supply.price(fields(k)) for k in p])
        h[position, position] = d.T.ravel()
        prices.append(np.linalg.eigvalsh(h)[:n].sum())
    return dict(count=len(prices), mirror=prices[-1]-prices[0],
                mixed=min(prices[1:-1])-prices[0], connected=components(q))
