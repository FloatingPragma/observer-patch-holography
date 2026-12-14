"""One source-loaded guide with two successive charge counts and a passive store."""

from itertools import product
from math import asin, pi, sqrt

import numpy as np
from scipy.sparse.linalg import expm_multiply

from ..charged_ring import spin
from ..internal_charge.balance import clock
from ..internal_charge.contacts import REST, SIDE, SITES, axes, port, shift
from ..internal_charge.occupied import band as balanced
from . import probe


def survey(s):
    """Prepare from the neutral clock and the two-order return probabilities."""
    g = asin(sqrt(clock()[1][0]))
    if s.signed:
        diff = probe.ports(s.pair).sum(axis=0)
        if diff[0] <= diff[1]+1e-12:
            raise ValueError("This preparation requires a positive quadrature")
        return g*(diff[0]-diff[1]), g
    loss = 2*probe.signs(s.pair)[:, 1].sum()
    if s.same or abs(s.factor-1) > 1e-12 or not 0 < 3*loss < 1:
        raise ValueError("This preparation needs an isolated positive edge")
    return 3*g*loss, g


def band(q, d, g):
    x = (d-g*(3-np.cos(q).sum()))*np.eye(2)
    y = -1j*g*np.einsum("i,ijk->jk", np.sin(q), axes())
    return np.block([[x, y], [-y, -x]])


def occupied(s):
    """Fill the lower pair in the survey and also prepare two localized packets."""
    d, g = survey(s)
    full = s.dim == 10
    sea = []
    packets = np.zeros((s.h.shape[0], 2), complex)
    for q in product(2*pi*np.arange(SIDE)/SIDE, repeat=3):
        w = port(q, full)
        h = (balanced if s.signed else band)(q, d, g)
        freq = np.linalg.norm(h[:, 0])
        # Choose nonvanishing projections for each sign, including at the zone edge.
        zero = np.tile(np.eye(2), (2, 1))
        up = zero.copy()
        if s.signed:
            up[2:] *= -1
        low = (np.eye(4)-h/freq) @ zero
        high = (np.eye(4)+h/freq) @ up
        sea.append(w @ (low/np.linalg.norm(low, axis=0)))
        packets += w @ (high/np.linalg.norm(high, axis=0))/sqrt(SITES)
    return np.column_stack(sea), packets


def launches(s):
    rest = port(REST, s.dim == 10)
    ground, _ = occupied(s)
    return dict(ref=ground, extra=np.column_stack([ground, rest[:, 0]]), hole=ground[:, 1:])


def weigh(s):
    bills = {}
    anchor = None
    for name, v in launches(s).items():
        work = s.work(v)
        hv = s.h @ v
        off = np.linalg.norm(hv - v @ (v.conj().T @ hv))
        if anchor is None:
            anchor = work
        change = v.shape[1]-2*SITES
        # Store and guide have the same route code. Field and three independent
        # neutral sign changes are metered outside the guide.
        bills[name] = dict(count=int(v.shape[1]), park=1-change, signs=work.tolist(),
                           width=float(off), electric=float(-change*s.store),
                           raw=float(sum((work-anchor)[:-1])-change*(s.store+s.cost)))
    return bills


def exchange(s, axis=0):
    sea, packets = occupied(s)
    move = shift(axis)**(SIDE//2)

    def transfer(v):
        return np.stack([move @ a for a in v.reshape(2, SITES, -1)]).reshape(v.shape)

    results = {}
    for key, i in (("aligned", 0), ("opposite", 1)):
        v = np.column_stack([sea, packets[:, 0], transfer(packets)[:, i]])
        if np.linalg.norm(v.conj().T @ v-np.eye(v.shape[1])) > 1e-10:
            raise ValueError("Packet ports overlap")
        results[key] = float(spin.overlap(v, transfer(v)).real)
    return results


def spread(s):
    """Local load after placing the two occupied banks on identical free contacts."""
    sea, packets = occupied(s)
    v = np.column_stack([sea, packets[:, 0]])
    out = expm_multiply(-1j*s.h, v, start=0, stop=4, num=5)
    charge = []
    for z in out:
        p = z.reshape(2, SITES, s.dim, -1)
        total = (abs(p)**2).sum(axis=(0, 2, 3))
        background = (abs(p[:, :, :, :-1])**2).sum(axis=(0, 2, 3))
        charge.append((total-background).tolist())
    return charge


def turns(s):
    if s.dim != 10:
        raise ValueError("Need the complete spin code")
    order = spin.compare_orders()
    result = {}
    for name, v in launches(s).items():
        w = np.einsum("ab,xbi->xai", order, v.reshape(-1, 10, v.shape[1]))
        result[name] = float(spin.overlap(v, w.reshape(v.shape)).real)
    return result
