"""Check the charge, order and two-copy signs on the resolved arrival."""

from math import asin

import numpy as np

from ..balanced_tip import charge
from ..port_crossings import transport, tree
from ..port_motion import ports
from .instruments import STOPS, binomial, interval, multinomial

SEED = 1657


def probe(rng, q):
    """Compare a blank, one calibrated colour, and the unknown root after admission."""
    k = [binomial(rng, charge.fringes([charge.phase(0, f)])[0, 0]) for f in (0, 1, q)]
    a, b, x = [[asin(2*p-1) for p in interval(hit)] for hit in k]
    unit = b[0]-a[1], b[1]-a[0]
    return dict(counts=k, thirds=charge.divide((x[0]-a[1], x[1]-a[0]), unit))


def crossing(q, repeated):
    """Exchange every pair of modes through a spare. Test every two-copy input."""
    guide = tree.Tree(48, q, repeated=repeated)
    phases = set()
    for i, j in np.ndindex(24, 24):
        word = (1 << i) | (1 << (24+j))
        phase = 1
        for k in range(24):
            word, u = guide.swap(word, k, 24+k)
            phase *= u
        if word != (1 << j) | (1 << (24+i)):
            raise ValueError("The two arms failed to exchange")
        phases.add(phase)
    if len(phases) != 1:
        raise ValueError("The unresolved angular port changes the phase")
    return phases.pop()


def collect(waves):
    """Collect A one spacing onward, hand and address zero, including partner labels."""
    amp = np.fft.ifft([w.arrival(STOPS[0]) for w in waves], axis=0)[1]
    return amp/np.sqrt(np.mean([w.keep[-1] for w in waves]))


def report(side, waves):
    rng = np.random.default_rng(SEED+side)
    x = collect(waves)
    p = float(np.linalg.norm(x)**2)
    a = x/np.sqrt(p)
    rho = a @ a.conj().T
    q = 3 if side else -3
    turns = transport.turns(ports.links(q))
    u, v, w = [turns[i] for i in transport.frames()[0]]
    identity = np.eye(24)
    orders = []
    for left, right in ((u @ v, v @ u), (w @ w, identity), (u @ v @ u @ v, identity)):
        rates = [float(np.linalg.norm((left+s*right) @ x)**2/4) for s in (1, -1)]
        orders.append(multinomial(rng, rates))
    swap = []
    for repeated in (False, True):
        sign = crossing(q, repeated)
        # The two unobserved partners are independent. Compare a crossing with idle.
        bright = (1+sign*float(np.trace(rho @ rho).real))/2
        swap.append(multinomial(rng, [p*p*bright, p*p*(1-bright)]))
    return dict(seed=SEED+side, admitted=binomial(rng, p), field=probe(rng, q),
                order=orders, exchange=swap)
