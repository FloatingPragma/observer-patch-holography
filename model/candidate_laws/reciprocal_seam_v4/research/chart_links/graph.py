"""Three contacts from the actual port permutations and the electric stabilizer."""

from collections import Counter
from functools import lru_cache
from itertools import combinations

import networkx as nx
import numpy as np

from ... import cell
from ...dynamics import RATE
from ..charged_words.words import group
from ..electric_frame import axis
from ..turn_pairs.vertex import physical

N = 60
I = np.eye(N)


@lru_cache(maxsize=1)
def section():
    """Choose one representative of each port map. Keep both residual half-turn flags."""
    w = group()
    reps = np.asarray(axis.classes())[:, :2].ravel()
    pairs = np.stack((reps, w.table[reps, w.central]), axis=1)
    if len(set(w.ports[j] for j in reps)) != N:
        raise ValueError("The chart list missed a port map")
    order = np.argsort(pairs.ravel())
    return reps, order//2, order % 2


def generator(j, *, label=5, left=False):
    """The two lifts differ by the central action on the transported material."""
    if label not in cell.LABELS:
        raise ValueError("Use a native material single")
    w = group()
    reps, index, changed = section()
    targets = w.table[j, reps] if left else w.table[reps, j]
    sign = w.charts[w.central][label-1, label-1]
    if abs(sign.imag) > 1e-12 or abs(abs(sign.real)-1) > 1e-12:
        raise ValueError("A full turn must have a definite sign")
    return I[:, index[targets]]*round(sign.real)**changed[targets]


def order(j):
    """Order seen on the twelve port names, ignoring the central sign."""
    w = group()
    u = w.unit
    for n in range(1, N+1):
        u = w.table[u, j]
        if u in (w.unit, w.central):
            return n
    raise ValueError("The spatial turn did not close")


def choices():
    """Separate all the fivefold turns by the order of the mixed circuit."""
    w = group()
    h = axis.fixed()[1]
    return {j: order(w.table[j, h]) for j in physical()}


def primitive():
    return next(j for j, period in choices().items() if period == 3)


def smaller():
    """Component bounds for every simple left-covariant graph of degree one or two."""
    w = group()
    reps = list(map(int, section()[0]))
    orders = Counter(order(k) for k in reps)
    flips = [k for k in reps if order(k) == 2]
    sizes = Counter(2*order(w.table[j, k]) for j, k in combinations(flips, 2))
    return dict(orders=dict(orders), two_flips=dict(sizes),
                largest=max(max(orders), max(sizes)))


def contacts(k=None, *, label=5, hand=1):
    """The ring follows one lift. Resolve the real and imaginary half-turn signs."""
    if hand not in (1, -1):
        raise ValueError("Choose one sign of the imaginary comparison")
    p = generator(primitive() if k is None else k, label=label)
    r = generator(axis.fixed()[1], label=label)
    bridge = (r+r.T)/2 + hand*(r-r.T)/(2j)
    return p, bridge


def pieces(k=None, **options):
    p, b = contacts(k, **options)
    return RATE*(2*I-p-p.T), RATE*(I-b)


def price(k=None, **options):
    return sum(pieces(k, **options))


def links(k=None, **options):
    """Emit the Hermitian pair on each edge just once."""
    p, b = contacts(k, **options)
    for u in range(N):
        v = int(np.argmax(abs(p[:, u])))
        yield u, v, p[v, u]
        if u % 2 == 0:
            yield u, u+1, b[u+1, u]


def layout(k):
    G = nx.Graph()
    G.add_weighted_edges_from(links(k))
    p, b = contacts(k)
    x = p+p.T+b
    e = np.linalg.eigvalsh(x)
    return dict(word=int(k), order=choices()[k], edges=G.number_of_edges(),
                components=nx.number_connected_components(G), planar=nx.is_planar(G),
                degrees=sorted(set(d for _, d in G.degree())),
                ground=int(sum(e > e[-1]-1e-9)), minimum=float(RATE*(3-e[-1])))


def audit():
    w = group()
    p, b = contacts()
    labels = []
    for label in cell.LABELS:
        e = np.linalg.eigvalsh(price(label=label))
        labels.append(dict(label=label, charge=int(cell.Q[label-1]), minimum=float(e[0]),
                           multiplicity=int(sum(e < e[0]+1e-9))))
    native = np.linalg.eigvalsh(price(w.table[w.central, primitive()]))
    return dict(layouts=[layout(j) for j in choices()], stocks=labels, smaller=smaller(),
                other_lift=float(native[0]), charges=axis.fixed(),
                ring_sign=float(np.linalg.matrix_power(p, 5)[0, 0]),
                lower_inner=float(abs(b[1, 0])**2))
