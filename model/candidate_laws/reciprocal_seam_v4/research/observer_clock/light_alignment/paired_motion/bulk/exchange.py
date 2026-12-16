"""Route the two moving tags through independently checked exchanges."""

import networkx as nx
import numpy as np

from ..assignment import circuits, pulse, records, turns
from ..survey import dynamics
from . import spin


def probe(stock):
    """Book a temporary vacant leaf at a terminal. Read both ends and undo."""
    move = dynamics.swap_term(stock, 0, 0)
    restore = dynamics.swap_term(move.left, move.right, move.flux)
    if (restore.left, restore.right, restore.flux) != (stock, 0, 0):
        raise ValueError("Charge probe did not close")
    return [move.flux, -move.flux]


def rail(pattern):
    """Two copies with l=r. Each pair of consecutive ends has a unique common relay."""
    sites = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 1], [0, 1, 1]])
    net = nx.Graph()
    shortest = []
    for h, s, _ in sites:
        shortest.append({(h, s), (h-1, s), (h, s-1)})
    hubs = sorted(set.union(*shortest))
    for k, row in enumerate(shortest):
        for hub in row:
            net.add_edge(k, 4+hubs.index(hub))
    tips = (0, 1, 2, 3)
    tri = (0, 1, 3)
    for route in (tips, tri):
        for i, j in zip(route, route[1:]+route[:1]):
            if not np.any(np.all(pattern.directions == sites[i]-sites[j], axis=1)):
                raise ValueError("Missing simultaneous move")
    one, a = circuits.trace(net, tips, False)
    two, b = circuits.trace(net, tips, True)
    if a != b or one[:2] != two[:2] or (one[2]-two[2]) % 4 != 2:
        raise ValueError("Port words disagree")
    # At the common junction the interfering charge writes even match before adjustment.
    scores = [float(pulse.contrast(pulse.THREE, records.replay(net, tri, pulse.THREE,
                                                              memory=memory)))
              for memory in (True, False)]
    np.testing.assert_allclose(scores, [1., -1.], atol=1e-14)
    return scores


def score(a, b, parity, protocol):
    """Compare the two actual mixed outputs, summing over either eigenbasis."""
    x, u = np.linalg.eigh(a)
    y, v = np.linalg.eigh(b)
    factor = 2 if protocol == pulse.FOUR else 1
    return float(factor*sum(p*q*turns.tagged(s, t, protocol, parity)
                            for p, s in zip(x, u.T) for q, t in zip(y, v.T)))


def projected(pattern, field):
    result, amplitude, pilot = spin.assay(pattern, field)
    # A powered reference arm supplies the pitch shift and complex attenuation.
    branches = [(amplitude+s*pilot*np.eye(2))/2 for s in (1, -1)]
    weights = [spin.norm(u) for u in branches]
    plus, minus = [u @ u.conj().T/(2*w) for u, w in zip(branches, weights)]
    tests = []
    for protocol in (pulse.THREE, pulse.FOUR):
        tests.append([score(plus, other, parity, protocol) for other, parity in
                      ((plus, -1), (minus, -1), (plus, 1), (np.eye(2)/2, -1))])
    return dict(period=result["period"], selected=weights, comparisons=tests,
                terminals=[probe(5), probe(4)])
