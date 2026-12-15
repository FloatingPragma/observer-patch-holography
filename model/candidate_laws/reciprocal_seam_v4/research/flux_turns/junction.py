"""Two independent openings, actual address translations and a matched return."""

from itertools import product
from math import sqrt

import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import DOUBLE, ElectricField, swap_term
from ...dynamics import PHASE_DENOMINATOR, Sector
from ..charged_words.words import N, group
from ..internal_charge.tree import OPENINGS
from .turns import Release

# H, A, B and C in local order. The two donors connect to A and B.
EDGES = ((0, 1), (0, 2), (0, 3))
START = {0: 0, 1: 5, 2: 5, 3: 0}
CROSS = (0, 2, 1, 0, 2, 1)
RETURN = (0, 2, 1, 1, 2, 0)


def load(left, right):
    s = ElectricField((*EDGES, (1, 4), (2, 5)))
    labels = dict.fromkeys(range(6), 0)
    for i, t in zip((1, 2), (left, right), strict=True):
        if t not in OPENINGS:
            raise ValueError("An unregistered collar was supplied")
        labels[i] = DOUBLE
        s.apply_term(i, i+3, t)
        if t.left == 4:
            t = swap_term(t.left, t.right, t.flux)
            s.apply_term(i, i+3, t)
        labels[i], labels[i+3] = t.left, t.right
    if any(s.divergence().values()) or labels[4] != 4 or labels[5] != 4:
        raise ValueError("Unreturned donor")
    return {i: labels[i] for i in range(4)}, [int(s.read(*edge)) for edge in EDGES]


def source(*, odd=True, ports=None):
    labels, fields = load(OPENINGS[0], OPENINGS[0])
    return Release(EDGES, labels, fields, odd=odd, ports=ports)


def prepare(setting):
    w = group()
    a, _ = w.prepare(1)
    if setting == "parallel":
        v = a
    elif setting == "orthogonal":
        v, _ = w.prepare(1, w.second)
    elif setting == "even":
        a = v = np.ones(N)/sqrt(N)
    else:
        raise ValueError("Unknown spin setting")
    return np.outer(a, v)


def translation(k, before, after, ports):
    """Independent word compiler. Only the hub has more than one gateway."""
    w = group()
    maps = [w.table[a] for a in ports]

    def product_map(row):
        out = np.arange(N)
        for p, exponent in zip(maps, row, strict=True):
            for _ in range(abs(exponent)):
                out = out[p if exponent > 0 else np.argsort(p)]
        return out

    step = np.zeros(3, dtype=int)
    step[k] = after[k]-before[k]
    return np.argsort(product_map(after))[product_map(before)[product_map(step)]]


def transport(s, start, k, v, ports):
    """Apply a permutation to the moving input and restore ascending holder order."""
    stop = s.swaps[k, start]
    if stop == start:
        raise ValueError("No crossing on this edge")
    a, b = s.edges[k]
    occupied = [i for i, x in enumerate(s.words[start]) if x == 5]
    if b in occupied:
        a, b = b, a
    axis = occupied.index(a)
    p = translation(k, s.fluxes[start], s.fluxes[stop], ports)
    out = np.take(v, np.argsort(p), axis=axis)
    occupied[axis] = b
    return out.T if occupied[0] > occupied[1] else out


def arm(s, path, v, ports):
    i = 0
    bills, cuts = [], []
    for k in path:
        v = transport(s, i, k, v, ports)
        i = s.swaps[k, i]
        f = s.fluxes[i]
        bills.append(sum(x*x for x in f))
        cuts.append(f)
    if i != 0:
        raise ValueError("The arm must return both occupied seats")
    return np.exp(-1j*sum(bills)/PHASE_DENOMINATOR)*v, bills, cuts


def contrast(setting, ports, copied=False):
    """The idle comparison retraces a half loop. Both arms pay every field."""
    s = Sector(EDGES, START, (0,)*3)
    v = prepare(setting)
    x, p, a = arm(s, CROSS, v, ports)
    y, q, b = arm(s, RETURN, v, ports)
    if p != q:
        raise ValueError("Unequal electric prices")
    z = 0. if copied and a != b else np.vdot(y, x).real
    return dict(cross=a, undo=b, squares=p, difference=float(np.clip((1-z)/2, 0, 1)))


def propagate(counts, setting, ports):
    """Use native two-seat amplitudes and whole permutations on both input arrays."""
    s = Sector(EDGES, START, (0,)*3)
    state = np.zeros((len(s.words), N, N), complex)
    state[0] = prepare(setting)
    rows = []
    for n in range(counts):
        k = n % 3
        u = expm(-1j*s._generator((k,)))
        out = u.diagonal()[:, None, None]*state
        for i, j in enumerate(s.swaps[k]):
            if i != j:
                out[j] += u[j, i]*transport(s, i, k, state[i], ports)
        state = out
        rows.append((abs(state)**2).sum(axis=(1, 2)))
    return np.array(rows)


def replay(ports):
    collars = [load(l, r) for l, r in product(OPENINGS, repeat=2)]
    if not all(labels == START and flux == [0]*3 for labels, flux in collars):
        raise ValueError("Collars disagree")
    return dict(collars=len(collars),
                **{setting: contrast(setting, ports) for setting in
                   ("parallel", "orthogonal", "even")},
                copied=contrast("parallel", ports, True))
