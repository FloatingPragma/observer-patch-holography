"""Release one or two mobile loads on the complete native carrier."""

from collections import deque
from itertools import product
from math import exp, factorial

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply

from ...flight import layout
from ...algebra import native_matrices

SHORT = 1 / 1024
END = 1 / 32
MIDPOINTS = 16
MID_TIMES = tuple((i + 0.5) * END / MIDPOINTS for i in range(MIDPOINTS))
TIMES = tuple(sorted({0, SHORT, 2 * SHORT, 1 / 64, END, *MID_TIMES}))
FREE = (0, 1, 2, 4, 8)
DEPTH = 7
MASKS = tuple(product(range(2), repeat=2))


def addresses(car):
    sites, x, far = layout(car)
    endpoints = set(sum((list(e) for e in sites), []))
    for y in car.neighbours[x]:
        if y in endpoints:
            continue
        valid = [
            z
            for z in car.neighbours[x]
            if z not in endpoints | {y} and z not in car.neighbours[y]
        ]
        if valid:
            return sites, x, y, valid[0], far
    raise ValueError("No two independent unmarked arms")


def open_edges(car, sites, mask):
    closed = {tuple(sorted(e)) for e, bit in zip(sites, mask, strict=True) if bit}
    return closed, [e for e in car.seams if e not in closed]


def material(car, sites, mask, q, k, x, y, source=None):
    """Assemble native columns on the launch sector. Outside hops enter an analytic error bound."""
    closed, _ = open_edges(car, sites, mask)
    words, _, h4, c2, _ = native_matrices()
    price = {w: h4[i][i] / 4 + k * c2[i][i] / 2 for i, w in enumerate(words)}
    # Recover every native off-diagonal swap from the physical local column.
    for i, (a, b) in enumerate(words):
        if a != b:
            assert h4[words.index((b, a))][i] == -2
    types = (q,) if source is None else (q, 2)

    def canon(w):
        return tuple(sorted(w)) if types == (2, 2) else tuple(w)

    initial = [canon((p,) if source is None else (p, source)) for p in (x, y)]
    states = list(initial)
    index = {w: i for i, w in enumerate(states)}
    queue = deque((w, 0) for w in states)
    rows = []
    cols = []
    values = []
    while queue:
        state, depth = queue.popleft()
        occupied = dict(zip(state, types, strict=True))
        original = {tuple(sorted((p, v))) for p in state for v in car.neighbours[p]}
        # Subtract only the uniform energy zero and the independent parked-head generators.
        diag = k * sum((-car.degree[p]) * s * s for p, s in occupied.items())
        j = index[state]
        for a, b in sorted(original - closed):
            left, right = occupied.get(a, 0), occupied.get(b, 0)
            diag += price[left, right]
            if left == right:
                continue
            nxt = canon(b if p == a else a if p == b else p for p in state)
            if nxt not in index:
                if source is not None and depth >= DEPTH:
                    continue
                index[nxt] = len(states)
                states.append(nxt)
                queue.append((nxt, depth + 1))
            rows.append(index[nxt])
            cols.append(j)
            values.append(-0.5)
        rows.append(j)
        cols.append(j)
        values.append(diag)
    h = sparse.coo_matrix(
        (values, (rows, cols)), shape=(len(states), len(states))
    ).tocsr()
    assert (h - h.T).nnz == 0
    return h, states, index


def pair_pointers(states, index, q, x, y, source):
    lookup = {}
    for i, st in enumerate(states):
        for pos in (x, y):
            if pos not in st or (source is not None and x in st and y in st):
                continue
            if source is not None and q != 2 and st[0] != pos:
                continue
            rest = tuple(v for v in st if v != pos)
            lookup.setdefault(rest, [-1, -1])[int(pos == y)] = i
    # Missing partners outside the finite expansion have zero amplitude in its approximation.
    return np.array(list(lookup.values()), dtype=int).T


def propagate(h, initial, times):
    v = initial.copy()
    prev = 0
    for t in times:
        if t > prev:
            v = expm_multiply(-1j * (t - prev) * h, v)
        prev = t
        yield v


def release(car, sites, mask, q, k, x, y, source):
    h, states, index = material(car, sites, mask, q, k, x, y, source)
    init = np.zeros((len(states), 2), complex)
    init[:2] = np.array([[1, 1], [1, -1]]) / np.sqrt(2)
    pairs = pair_pointers(states, index, q, x, y, source)
    out = []
    for wave in propagate(h, init, TIMES):
        assert np.max(abs(np.sum(abs(wave) ** 2, axis=0) - 1)) < 3e-11
        a, b = np.vstack([wave, np.zeros((1, 2))])[pairs]
        left, right = (np.sum(abs(z) ** 2, axis=0) for z in (a, b))
        inward = -2 * np.imag(np.sum(a.conj() * b, axis=0))
        live = left + right
        quadrature = np.stack(
            ((live + inward) / 2, (live - inward) / 2, 1 - live), axis=1
        )
        ports = np.stack((left, right, 1 - live), axis=1)
        out.append(np.maximum([quadrature, ports], 0))
    return np.array(out)


def remote(car, sites, mask, q, k, x, y, far):
    h, states, index = material(car, sites, mask, q, k, x, y)
    initial = np.zeros(len(states), complex)
    initial[0] = 1
    return np.array([abs(v[index[(far,)]]) ** 2 for v in propagate(h, initial, FREE)])


def clock_geometry_prediction(car, verified_open, rest, qscale, x, far):
    """Independent forecast from the observed transport graph and measured ordinary rest clock."""
    a, b = np.array(verified_open).T
    adjacency = sparse.coo_matrix(
        (np.ones(2 * len(a)), (np.r_[a, b], np.r_[b, a])), shape=(car.n, car.n)
    ).tocsr()
    degree = np.asarray(adjacency.sum(axis=1)).ravel()
    missing = car.degree - degree
    h = (sparse.diags(degree) - adjacency) * qscale / 2 - sparse.diags(
        rest * missing / 6
    )
    v = np.zeros(car.n, complex)
    v[x] = 1
    return [float(abs(wave[far]) ** 2) for wave in propagate(h, v, FREE)]


def truncation(t):
    # Every state has at most twelve off-diagonal swaps of modulus 1/2.
    # The full and compressed time-ordered paths through order DEPTH agree.
    # Diagonal energies only give unit phases. Sum both remainders, then bound
    # the expectation of an operator of norm one by twice the wave-norm error.
    x = 6 * t
    return 4 * exp(x) * x ** (DEPTH + 1) / factorial(DEPTH + 1)
