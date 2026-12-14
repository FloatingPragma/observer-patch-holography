"""Two filled holders and two empty ones. No restriction on central transfers."""

from math import log, sqrt

import numpy as np
from scipy.linalg import expm

from ...dynamics import RATE, Sector
from ..chart_links import graph, source
from . import forecast, tip

EDGES = ((0, 1), (1, 2), (2, 3))
LABELS = {0: 5, 1: 5, 2: 0, 3: 0}
N = graph.N


def sector(f):
    return Sector(EDGES, LABELS, (0, f, 0))


def order(s):
    """Empty, four relative positions of vacancy and extra, then two transfers."""
    words = [(5, 5, 0, 0)]
    for left in ((5, 0), (0, 5)):
        for right in ((5, 0), (0, 5)):
            words.append(left+right)
    words.append((0, 0, 5, 5))
    return np.array([s.words.index(w) for w in words])


def side(hole, bridge):
    """Sum the two chart paths without diagonalizing or selecting a wave."""
    p, b = graph.contacts()
    v = np.block([[2*graph.I-p-p.T, p.T-p], [p-p.T, 2*graph.I+p+p.T]])
    h = RATE*v/2 + RATE*bridge*np.kron(np.diag([1, 0]), graph.I-b)
    return h.conj() if hole else h


def matrix(v, ids):
    """View the four intermediate words as two location and chart factors."""
    return v[ids[1:5]].reshape(2, 2, N, N).transpose(0, 2, 1, 3).reshape(2*N, 2*N)


def write(v, ids, x):
    v[ids[1:5]] = x.reshape(2, N, 2, N).transpose(0, 2, 1, 3).reshape(4, N, N)


def input_state(ids, pair):
    v = np.zeros((6, N, N), complex)
    if pair:
        x = tip.cool()[0]
        write(v, ids, np.outer(x.conj(), x))
    else:
        x, _ = source.prepare()
        v[ids[0]] = np.outer(x.conj(), x)
    return v


def experiment(f, t, *, shift=0., odd=0., bridge=True, pair=False, equivalent=False):
    """The middle pulse uses the bare exchange and all three electric squares."""
    s = sector(f)
    ids = order(s)
    v = input_state(ids, pair)
    mid = RATE*(np.eye(6)-np.eye(6)[s.swaps[1]])
    field = np.diag(s.electric)
    pulse = expm(-1j*(mid+field))
    a, b = side(True, bridge), side(False, bridge)
    if equivalent:
        a = b = RATE*np.kron([[1., -1.], [-1., 1.]], graph.I)
    a, b = a+(shift-odd)*tip.I, b+(shift+odd)*tip.I
    costs = []

    def readings():
        x = matrix(v, ids)
        return [float(np.vdot(v, np.einsum("ab,bij->aij", field, v)).real),
                float(np.vdot(v, np.einsum("ab,bij->aij", mid, v)).real),
                float(np.vdot(x, a @ x).real), float(np.vdot(x, x @ b.T).real)]

    costs.append(readings())
    v = np.einsum("ab,bij->aij", pulse, v)
    costs.append(readings())
    # Only the middle four words have a mobile single on each outer link.
    d = field[ids[1], ids[1]]
    left = field[ids[3], ids[3]]-d
    right = field[ids[2], ids[2]]-d
    if abs(field[ids[4], ids[4]]-d-left-right) > 1e-12:
        raise ValueError("The side fields do not separate")
    u = expm(-1j*t*(a+left*tip.LEAF))
    w = expm(-1j*t*(b+right*tip.LEAF))
    y = np.exp(-1j*t*d)*u @ matrix(v, ids) @ w.T
    v[ids[[0, 5]]] *= np.exp(-1j*t*field.diagonal()[ids[[0, 5]]])[:, None, None]
    write(v, ids, y)
    costs.append(readings())
    v = np.einsum("ab,bij->aij", pulse, v)
    costs.append(readings())
    first, opened, held, last = costs
    switches = [first[1], sum(opened[2:])-opened[1], held[1]-sum(held[2:]), -last[1]]
    drift = [opened[0]+opened[1]-first[0]-first[1],
             held[0]+sum(held[2:])-opened[0]-sum(opened[2:]),
             last[0]+last[1]-held[0]-held[1]]
    if max(*map(abs, drift), abs(last[0]-first[0]-sum(switches))) > 1e-9:
        raise ValueError("A field hold or switch was omitted")
    probs = np.sum(abs(v[ids])**2, axis=(1, 2))
    vacuum, low = [float(abs(np.vdot(input_state(ids, k), v))**2) for k in (False, True)]
    spatial = tip.spatial()
    tag = [float(np.linalg.norm(spatial.conj().T @ z @ spatial.conj())**2) for z in v[ids]]
    if abs(sum(probs)-1) > 1e-9 or sum(tag) > 1+1e-9:
        raise ValueError("Missing terminal words")
    return dict(field=f, count=t, prices=costs, switches=switches, probabilities=probs.tolist(),
                vacuum=vacuum, low=low, outside=float(max(0., 1-sum(tag))),
                flux=[list(map(int, s.fluxes[j])) for j in ids])


def sample(prediction, trials=2_000_000, risk=.01, seed=787):
    if not isinstance(trials, int) or trials < 1 or not 0 < risk < 1:
        raise ValueError("Invalid trial plan")
    rng = np.random.default_rng(seed)
    error = sqrt(log(12*len(forecast.BOOKINGS)/risk)/(2*trials))+1e-8
    rows = []
    for (f, t), target in zip(forecast.BOOKINGS, prediction["wires"], strict=True):
        if (f, t) != (target["field"], target["count"]):
            raise ValueError("Wrong middle-link comparison")
        result = experiment(f, t)
        k = rng.multinomial(trials, result["probabilities"])
        for hit, (lo, hi) in zip(k/trials, target["intervals"], strict=True):
            if not lo-error <= hit <= hi+error:
                raise ValueError("The two-link composition failed")
        rows.append(dict(**result, hits=k.tolist()))
    return dict(trials=trials, risk=risk, seed=seed, error=error, rows=rows)
