"""What fraction of a turn can follow a recorded swap on Spindle?"""
from itertools import product

import numpy as np

from ..unison_loom import reader
from . import charged_flight as cf, clock

BITS = np.array(list(product([0, 1], repeat=3)))
SPLIT = np.array([clock.AXIS, np.eye(3)-clock.AXIS])


def tickets(info, signs):
    """Keep the age-one hands with exactly one transfer and no lost mark."""
    rows, _ = cf.traces(info, signs)
    mask = ((rows["age"] == 1) & (rows["hops"] == 1)
            & (rows["opening"] == rows["closing"]) & (rows["write"] <= cf.STOP))
    return rows[mask]


def factors(info, tape, signs):
    """Operators through the sending port, then through the receiving ports."""
    rows = tickets(info, signs)
    mesh = reader.layout(info)
    code = clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    contrast = tape["lo"]-tape["hi"]
    left, right = mesh.pair.T
    edge = np.zeros((mesh.n, 3), int)
    edge[left, mesh.slot[:, 0]] = edge[right, mesh.slot[:, 1]] = np.arange(len(left))
    lookup = {tuple(p): j for j,p in enumerate(mesh.pair)}
    drive = np.zeros((len(left), 5, 5), complex)
    before, after = [], []
    for t in range(min(cf.STOP, len(signs))):
        pulse = reader.pulses(clock.ports.H[mesh.port], np.sqrt(reader.S)*contrast[t]/2)
        if not t:
            link = pulse.copy()
        opened = rows[rows["write"] == t+1]
        for r in opened:
            i, j = int(r["origin"]), int(r["end"])
            e = lookup[min(i,j), max(i,j)]
            departure, arrival = mesh.slot[e] if i < j else mesh.slot[e, ::-1]
            op = np.eye(5)
            for s in edge[i, :departure+1]:
                op = (pulse[s] if left[s] == i else pulse[s].conj().T) @ op
            before.append(op)
            op = link[e] if i<j else link[e].conj().T
            for s in edge[j, arrival+1:]:
                op = (pulse[s] if left[s] == j else pulse[s].conj().T) @ op
            after.append(op)
        if t+1 < min(cf.STOP, len(signs)):
            c = code[left, t, mesh.slot[:, 0]]
            _, gradient = reader.loops_and_gradient(mesh, link)
            drive += (c//3%3-c//27)[:, None, None]*reader.Y-reader.H*gradient
            link = link @ reader.drift(drive)
    return rows, np.asarray(before), np.asarray(after)


def spectrum(rows, u, v):
    # Three triplet rotations. First at opening, then between the
    # sending pulse and the link, then immediately before projection.
    terms = np.empty((len(rows), 9), complex)
    for k,(a,b,c) in enumerate(BITS):
        terms[:, k] = (SPLIT[c] @ v[:, :3, :3] @ SPLIT[b] @ u[:, :3, :3] @ SPLIT[a])[:, 0, 0]/2
    terms[:, 8] = (v @ u)[:, 3, 3]*np.where(rows["end"]%2, -1j, 1.)/2
    return terms


def panel(key):
    inputs = factors(*cf.delivery(key))
    return inputs[0], spectrum(*inputs)


def harmonics(terms):
    """Nonconstant coefficients of the observed plus probability."""
    coeff = {}
    ix = np.vstack((np.c_[BITS, np.zeros(8,int)], [0,0,0,1]))
    for j in range(len(ix)):
        for i in range(j):
            k = tuple(ix[j]-ix[i])
            coeff[k] = coeff.get(k, 0.)+2*terms[:, i].conj()*terms[:, j]
    m = np.stack(list(coeff.values()), axis=1)
    return np.array(list(coeff)), np.column_stack((m.real, m.imag))


def probability(terms, angles):
    low = np.exp(-1j*(BITS @ np.array(angles)))
    high = np.exp(-1j*cf.RHO*sum(angles))
    return abs(terms[:, :8] @ low + terms[:, 8]*high)**2
