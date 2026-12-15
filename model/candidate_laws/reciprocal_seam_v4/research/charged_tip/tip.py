"""An electric return on an internal link. Keep both flags and both material positions."""

from math import sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from ..chart_links import graph, source
from ..charged_words.words import group
from ..turn_pairs.vertex import physical

I = np.eye(2*graph.N)
LEAF = np.kron(np.diag([0, 1]), graph.I)
ROUNDS = 8


def cable(label=5, f=0, hole=False):
    """The occupied reference for a vacancy has one lower on each end."""
    stock = {0: 0, 1: label} if hole else {0: label, 1: 0}
    return Sector([(0, 1)], stock, [f])


def contact(label=5, hole=False, *, lift=None, bridge=True):
    """Coherent sum and difference at the endpoints of the oriented chart step."""
    p, b = graph.contacts(lift, label=label)
    mix = np.kron(np.array([[1., 1.], [1., -1.]])/sqrt(2), graph.I)
    empty = 0*graph.I
    moved = np.block([[empty, p.T], [p, empty]])
    exchange = mix @ moved @ mix
    check = np.kron(np.diag([int(bridge), 0]), graph.I-b)
    return exchange, check.conj() if hole else check


def parts(label=5, f=0, hole=False, **settings):
    s = cable(label, f, hole)
    x, check = contact(label, hole, **settings)
    field = np.kron(np.diag(s.electric), graph.I)
    return RATE*(I-x), RATE*check, field


def release(label=5, f=0, hole=False, **settings):
    return sum(parts(label, f, hole, **settings))


def launch(hole=False):
    x, _ = source.prepare()
    return np.r_[x.conj() if hole else x, 0*x]


def work(x, pieces):
    return np.array([np.vdot(x, h @ x).real for h in pieces])


def comparison(t, label=5, f=0, hole=False):
    """Echo the parked field and match it with a charged spectator on the live path."""
    if not isinstance(t, int) or t <= 0 or t % 2:
        raise ValueError("Both arms need two equal positive holds")
    edge = cable(label, f, hole)
    flip = np.eye(2)[edge.swaps[0]]
    wait = np.diag(np.exp(-.5j*t*edge.electric))
    echo = flip @ wait @ flip @ wait
    # The spectator starts and ends at home. In the parked arm it stays there.
    idle = np.kron(echo, graph.I)*wait[0, 0]**2
    live = expm(-1j*t*release(label, f, hole))*echo[0, 0]
    return idle.conj().T @ live


def cool(label=5, f=0, hole=False):
    """Two counts against idle per round. Accumulate unconditioned work at every exit."""
    v = launch(hole)
    pieces = parts(label, f, hole)
    h = sum(pieces)
    before = work(v, pieces)
    reference = cable(label, f, hole).electric[0]
    u = comparison(2, label, f, hole)
    losses = []
    for _ in range(ROUNDS):
        y = u @ v
        miss = (v-y)/2
        losses.append([float(np.linalg.norm(miss)**2), *work(miss, pieces).tolist()])
        v = (v+y)/2
    kept = float(np.linalg.norm(v)**2)
    if kept < 1e-8:
        raise ValueError("No resolved continuing branch")
    v /= sqrt(kept)
    costs = work(v, pieces)
    total = np.sum(losses, axis=0)+[kept, *(kept*costs)]
    if abs(total[0]-1)+abs(sum(total[1:])-sum(before)) > 1e-10:
        raise ValueError("Missing filter output")
    return v, dict(initial=before.tolist(), losses=losses, kept=kept,
                   accepted=costs.tolist(), price=float(sum(costs)-reference),
                   width=float(np.linalg.norm(h @ v-sum(costs)*v)))


def spatial():
    """Both signs of the right turn, keeping the spatial doublet in every copy."""
    a = sum(graph.generator(j, left=True) for j in physical())/12
    e, u = np.linalg.eigh(a)
    if sum(e > .5) != 4:
        raise ValueError("Wrong spatial representation")
    return u[:, e > .5]


def spectrum(label=5, f=0, hole=False, **settings):
    h = release(label, f, hole, **settings)
    l, u = np.linalg.eigh(h)
    keep = l < l[0]+1e-9
    c = np.kron(np.eye(2), spatial())
    ground = u[:, keep]
    reference = cable(label, f, hole).electric[0]
    return dict(label=label, field=f, hole=hole, dimension=int(keep.sum()),
                price=float(l[0]-reference), next=float(l[keep.sum()]-reference),
                spatial_weight=float(np.linalg.norm(c.conj().T @ ground)**2)
                if label in (4, 5) else None)


def leakage(label=5):
    """A copied address destroys the coherent comparison at fixed tip occupation."""
    v, _ = cool(label)
    h = release(label)
    z = np.kron(np.eye(2), spatial())
    marked = np.zeros_like(h)
    for j in range(graph.N):
        x = np.zeros_like(v)
        x[j::graph.N] = v[j::graph.N]
        marked += np.outer(x, x.conj())
    return dict(before=float(np.linalg.norm(z.conj().T @ v)**2),
                after=float(np.trace(z.conj().T @ marked @ z).real),
                energy=float(np.trace(h @ marked).real),
                tip_drift=float(np.trace(LEAF @ marked).real-np.vdot(v, LEAF @ v).real))


def audit():
    w = group()
    other = w.table[w.central, graph.primitive()]
    return dict(stocks=[spectrum(j) for j in range(1, 6)], vacancy=spectrum(hole=True),
                no_bridge=spectrum(bridge=False), other_lift=spectrum(lift=other),
                bias=[spectrum(f=f) for f in (-1, -2, 1)],
                mark=leakage(), neutral_mark=leakage(4))
