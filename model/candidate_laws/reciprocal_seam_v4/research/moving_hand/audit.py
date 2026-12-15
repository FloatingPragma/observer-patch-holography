"""Compare full pulses with the stationary guide and price the electric tree."""

from itertools import permutations
from math import sqrt

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from ...dynamics import PHASE_DENOMINATOR, RATE
from ....reciprocal_seam.electric import CHARGE_THIRDS, swap_term
from ..port_motion import ports
from . import forecast, graph


def path_price(stock, levels):
    """Descend from the root, compare both copies, then reverse to the empty line."""
    q = CHARGE_THIRDS[stock]
    outward = swap_term(stock, 0, 0)
    inward = swap_term(0, stock, 0)
    if outward.flux != -q or inward.flux != q:
        raise ValueError("Missing reciprocal electric copy")
    back = swap_term(outward.left, outward.right, outward.flux)
    if (back.left, back.right, back.flux) != (stock, 0, 0):
        raise ValueError("Transfer did not release its field")
    return levels*q*q/PHASE_DENOMINATOR


def charged_singles():
    """Compare every nonzero single and its conjugate, with and without storage."""
    depth = (graph.SIZE*graph.STEPS*graph.WIDTH*graph.SEATS-1).bit_length()
    for stock in (1, 2, 3, 5):
        q = CHARGE_THIRDS[stock]
        s = np.linalg.norm(ports.links(q), 2)
        r = 1-s/5
        field = path_price(stock, depth)
        extra = forecast.gap(RATE, r, 0)
        yield dict(stock=stock, q=q, depth=depth, field=field, relative=extra,
                   gross=field+RATE*(2-sqrt(2))+extra)


def matchings(blocks):
    """Split the graph into straight, crossed and single-link involutions."""
    groups = []
    for kind in range(3):
        rows = [[None]*graph.STEPS for _ in range(graph.STEPS)]
        for j, u in enumerate(blocks):
            if (j % 2 == 1) != (kind == 2):
                continue
            if kind < 2:
                m = u.tocoo()
                use = (m.row == m.col) if kind == 0 else (m.row != m.col)
                u = sparse.csr_matrix((m.data[use], (m.row[use], m.col[use])), shape=m.shape)
            rows[(j+1) % graph.STEPS][j] = u
            rows[j][(j+1) % graph.STEPS] = u.getH()
        groups.append(sparse.bmat(rows, format="csr"))
    return groups


def schedules(side, y):
    """Measure hand probabilities and signed work in all six whole-pulse orders."""
    blocks = list(graph.edges(graph.lanes(side, 0), path=graph.rim(6*side-3)))
    h = graph.generator(blocks)
    layers = matchings(blocks)
    x = np.zeros(h.shape[0], complex)
    x[:24] = y

    def hand(z):
        return np.sum(abs(z.reshape(graph.STEPS, -1))**2, axis=1)

    direct = [hand(expm_multiply(-1j*t*h, x)) for t in (1, 3)]
    result = []
    for order in permutations(range(3)):
        v = x
        switches = []
        for i, j in zip(order, order[1:]+order[:1], strict=True):
            v = ((1-1j)/2)*(v+1j*(layers[i] @ v))
            switches.append(float(RATE*np.vdot(v, (layers[i]-layers[j]) @ v).real))
        result.append(dict(order=order, cost=switches, hand=hand(v).tolist(),
                           variation=[float(abs(hand(v)-d).sum()/2) for d in direct]))
    return dict(reference=[d.tolist() for d in direct], orders=result)
