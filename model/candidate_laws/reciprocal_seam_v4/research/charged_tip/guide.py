"""What reaches another observer when the outer return remains active?"""

from math import sqrt

import numpy as np
from scipy.linalg import eigh, expm

from ...dynamics import RATE, Sector
from ..charged_words.words import group
from ..chart_links import graph, source
from ..flux_turns import turns
from . import tip


def tree(fields, label=5):
    """Attach an empty tip to every trunk holder. Enumerate every physical word."""
    n = len(fields)+1
    trunk = [(j, j+1) for j in range(n-1)]
    leaves = [(j, j+n) for j in range(n)]
    initial = {j: label if j == 0 else 0 for j in range(2*n)}
    s = Sector(trunk+leaves, initial, (*fields, *(0,)*n))
    ids = [next(j for j, w in enumerate(s.words) if w[k] == label)
           for i in range(n) for k in (i, i+n)]
    return s, ids


def crossing(s, ids, k, whole):
    """Move the tips by first bringing each to its home and undoing both moves."""
    n = len(ids)//2
    swap = s.swaps[k]
    if whole:
        fold = s.swaps[n-1+k][s.swaps[n+k]]
        swap = swap[fold[swap[fold]]]
    return np.eye(len(ids))[swap][np.ix_(ids, ids)]


def generator(s, ids, active, whole, label=5, *, lift=None):
    """One local rule for each matched pair of decorated holders."""
    field = np.diag(np.array(s.electric)[ids])
    for k in active:
        field += RATE*(np.eye(len(ids))-crossing(s, ids, k, whole))
    a, b = tip.parts(label, lift=lift)[:2]
    return np.kron(field, graph.I)+np.kron(np.eye(len(ids)//2), a+b)


def trunk(fields, label=5):
    n = len(fields)+1
    return Sector([(i, i+1) for i in range(n-1)],
                  {j: label if j == 0 else 0 for j in range(n)}, fields)


def stationary(fields, whole):
    """Comparison only. All overlapping trunk contacts are on at the same time."""
    s, ids = tree(fields)
    h = generator(s, ids, range(len(fields)), whole)
    floor = min(s.electric)
    parked = trunk(fields)
    e, u = eigh(parked.hamiltonian)
    work = e[0]-np.dot(abs(u[:, 0])**2, parked.electric)
    r = np.linalg.norm(tip.LEAF @ tip.cool()[0])**2
    values = np.linalg.eigvalsh(h)
    return dict(fields=fields, whole=whole, parked=float(e[0]-floor),
                live=float(values[0]-floor), difference=float(values[0]-e[0]),
                dimension=int(sum(values < values[0]+1e-9)), saving=float(work*r))


def reduced(fields):
    """A second calculation in the invariant home and tip columns, on the ordinary trunk."""
    g = RATE
    p, _ = graph.contacts()
    x = tip.launch()[:graph.N]
    c = np.vdot(x, p @ x).real
    s = sqrt(1-c*c)
    d = tip.cable().electric[1]
    h = np.array([[g*(1-c), -g*s], [-g*s, g*(1+c)+d]])
    v = [0]
    for f in fields:
        v.append(v[-1]+d*(1+2*f/3))
    eye = np.eye(len(v))
    k = np.diff(eye, axis=0)
    a = np.kron(eye, h)+np.kron(np.diag(v), np.eye(2))
    b = g*np.kron(k.T @ k, np.diag([1, 0]))
    return float(np.linalg.eigvalsh(a+b)[0]-min(v))


def replay(fields, counts, whole, label=5, *, lift=None):
    """Compare every site, including off-diagonal coherences and a spatial turn."""
    s, ids = tree(fields, label)
    plain = trunk(fields, label)
    ids0 = [w.index(label) for w in plain.words]
    a, _ = tip.cool(label)
    n = len(fields)+1
    v = np.kron(np.eye(n)[0], a)
    steps = [expm(-1j*generator(s, ids, layer, whole, label, lift=lift))
             for layer in plain.layers]
    for i in range(counts):
        v = steps[i % len(steps)] @ v
    out = v.reshape(n, -1)
    bare = plain.evolve(counts)[np.argsort(ids0)]
    inside = expm(-1j*counts*tip.release(label, lift=lift)) @ a
    z = np.vdot(np.outer(bare, a), out)
    probs = np.sum(abs(out)**2, axis=1)
    spin = [float(np.vdot(out, out @ np.kron(np.eye(2),
                  1j*graph.generator(j, left=True)).T).real) for j in turns.axes()]
    return dict(fields=fields, counts=counts, whole=whole, label=label,
                rates=probs.tolist(), plain=(abs(bare)**2).tolist(), spin=spin,
                drift=float(np.linalg.norm(out-np.outer(bare, inside))),
                visibility=float(abs(z)), lag=float(-np.angle(z)),
                cuts=[list(map(int, s.fluxes[j])) for j in ids])


def delivery():
    """One bare visit leaves behind the tip. Test both pieces with retained failures."""
    q = group()
    x = tip.cool()[0]
    y = np.kron(np.eye(2), graph.generator(q.first, left=True)) @ x
    y -= np.vdot(x, y)*x
    u = np.column_stack((x, y/np.linalg.norm(y)))
    s, ids = tree((0,))
    v = np.vstack((u, 0*u))
    # During this trunk visit the internal exchanges are parked on both sides.
    pulse = expm(-1j*s._generator((0,)))[np.ix_(ids, ids)]
    out = np.kron(pulse, graph.I) @ v
    left, right = np.split(out, 2)
    a = right.conj().T @ right
    b = u.conj().T @ right
    lost = right-u @ b
    lower = right[:graph.N, 0]/np.linalg.norm(right[:graph.N, 0])
    c = source.crossing(lower, lower)
    return dict(arrival=float(a[0, 0].real), missed=float(np.linalg.norm(left[:, 0])**2),
                intact=float(abs(b[0, 0])**2), high=float(np.linalg.norm(lost[:, 0])**2),
                reference=float(np.linalg.norm(a-a[0, 0]*np.eye(2))+
                                np.linalg.norm(b-b[0, 0]*np.eye(2))),
                exchange=c, ordinary=source.crossing(lower, lower, True),
                spin=[source.spin(lower, j) for j in turns.axes()])


def audit():
    w = group()
    alternate = w.table[w.central, graph.primitive()]
    return dict(delivery=delivery(),
                other_lift=replay((0, -3), 8, True, lift=alternate),
                static=[dict(**stationary(f, whole), ordinary_min=reduced(f))
                        for f in ((-1,), (-1, -2), (0, -3)) for whole in (False, True)],
                visits=[replay((0, -3), 8, whole, label)
                        for label in (5, 4) for whole in (False, True)])
