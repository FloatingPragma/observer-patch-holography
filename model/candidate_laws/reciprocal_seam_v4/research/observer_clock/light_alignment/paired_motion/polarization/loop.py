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
    """Compare filled minima with delivery and withdrawal at relaxed windings."""
    n = q.shape[0]
    if n > 12 or n % 4:
        raise ValueError("Use a small control with two tags and two copies")
    h = transport.hamiltonian(q, (0, 0)).toarray()
    position = np.arange(2*n)
    settings = np.array(list(product((1, 2), repeat=n)))
    bills = []
    for p in settings:
        d = np.array([supply.price(fields(k)) for k in p])
        h[position, position] = d.T.ravel()
        bills.append(np.linalg.eigvalsh(h).cumsum()[n-2:n+1])
    # C(1) = C(2). Include the entire filled reference when changing sectors.
    costs = np.asarray(bills)-bills[-1][1]
    same = np.all(settings[:, :n//2] == settings[:, n//2:], axis=1)
    mixed = np.any(settings != settings[:, :1], axis=1)
    return dict(count=len(costs), mirror=-costs[0, 1],
                mixed=costs[mixed, 1].min(), connected=components(q),
                uniform=costs[-1], relaxed=costs.min(axis=0),
                shared_tags=costs[mixed & same].min(axis=0),
                cheapest=settings[costs[:, 2].argmin()])
