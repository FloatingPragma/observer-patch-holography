"""A contact-action meter from charge and load stops on independent continuations."""

from functools import lru_cache
from math import acos, cos, hypot, sin, sqrt

import numpy as np
from scipy.linalg import expm

from ...... import dynamics as law


def pulses(f):
    return [expm(-1j * f._generator(layer)) for layer in f.layers]


def calibrate():
    """Case 1. The +1 starts at 4092. Repeat only its first incident pair."""
    f = law.Sector([(0, 1)], {0: 1, 1: 5}, [0])
    p, q = [float(abs(f.evolve(n)[1]) ** 2) for n in (1, 2)]
    w = 0.5 * acos(q / (2 * p) - 1)
    g = w * sqrt(p) / sin(w)
    return [p, q], g, 2 * sqrt(w * w - g * g) / 16


def basis(f, label, sites):
    return [
        next(k for k, x in enumerate(f.words) if x[f.owners.index(i)] == label)
        for i in sites
    ]


@lru_cache(None)
def pair(a, b):
    """Initial word (a,b), ordered so swap raises the field price or both charges vanish."""
    f = law.Sector([(0, 1)], {0: a, 1: b}, [0])
    u = pulses(f)[0]
    z = np.diag([1, -1])
    v = np.eye(2)
    read = []
    for _ in range(4):
        read.append(v.conj().T @ z @ v)
        v = u @ v
    return read


@lru_cache(None)
def triple(first):
    """Vacancy on home 2, touching home 0. Terminal load contrast on 0,1."""
    edges = [(0, 2), (0, 1)] if first else [(0, 1), (0, 2)]
    f = law.Sector(edges, {0: 4, 1: 0, 2: 0}, [0, 0])
    u, v = pulses(f)
    ids = basis(f, 4, range(3))
    t = (v @ u if first else u @ v @ u)[np.ix_(ids, ids[:2])]
    return t.conj().T @ np.diag([1, -1, 0]) @ t


@lru_cache(None)
def clearing():
    """When A holds 5 with 4 in BD, C is vacant. Read 5 at C after AC."""
    f = law.Sector([(0, 1)], {0: 5, 1: 0}, [0])
    return float(abs(f.evolve(1)[1]) ** 2)


def meter_rows(a, b, g, alpha, first=None, clear=False):
    """Raw terminal effects and real linear coefficients. Index zero is block mass."""
    z = pair(a, b)
    d = alpha * (law.Q[a] - law.Q[b]) ** 2 / 2
    if d:
        w = hypot(g, d)
        c = cos(2 * w)
        # Constant (axis-parallel) contribution in the measured charge imbalance.
        A = np.array([0, 1, -2 * c, 1]) / (2 * (1 - c))
        x = (w * w * A - np.array([0, d * d, 0, 0])) / (g * d)
        y = -(np.array([0, -c, 1, 0]) - (1 - c) * A) * w / (g * sin(2 * w))
        extra = z[2]
    else:
        assert (a, b) == (4, 0) and first is not None
        accept = clearing() if clear else 1
        extra = triple(first) * accept
        x = (
            np.array([0, 0, 1, -2 / accept])
            if first
            else np.array([0, -1, 0, -2 / accept])
        )
        y = np.array([0, 0, -1, 0])
    return np.stack([np.eye(2), *z[:2], extra]), np.stack(
        [np.array([1, 0, 0, 0]) - x, y]
    )


def blank_neighbor(f, k, word):
    """Choose a neighbouring vacancy by the outside reports only. No target mark."""
    pairset = set(f.edges[k])
    blocked = False
    for z in range(2):
        for j, edge in enumerate(f.edges):
            touched = set(edge) & pairset
            if j == k or not touched:
                continue
            (aux,) = set(edge) - touched
            (spot,) = touched
            if word[f.owners.index(aux)] == 0:
                return spot, j < k, blocked
            if z:
                assert (
                    word[f.owners.index(aux)] == 5
                    and k == 2
                    and j == 1
                    and len(f.edges) == 4
                )
                # AC clears A without touching BD. The incoming link is blank.
                assert f.edges[3][0] == aux and word[f.owners.index(f.edges[3][1])] == 0
                blocked = True
                return spot, j < k, blocked
    raise ValueError("No certified neighbour")


def scopes(f, k, g, alpha):
    """A block for each possible report off the selected pair, ordered by its two labels."""
    u, v = (f.owners.index(t) for t in f.edges[k])
    n = len(f.words)
    action = np.zeros((n, n), complex)
    flow = np.zeros_like(action)
    unequal = np.zeros_like(action)
    settings = []
    for i, j in enumerate(f.swaps[k]):
        if i >= j:
            continue
        left, right = i, int(j)
        tag = f.words[i]
        a, b = tag[u], tag[v]
        first = None
        clear = False
        if law.Q[a] != law.Q[b]:
            if f.electric[left] > f.electric[right]:
                left, right = right, left
                a, b = b, a
            assert f.fluxes[left][k] == 0
            orient = 1 if f.words[left][u] == a else -1
        else:
            touched, first, clear = blank_neighbor(f, k, tag)
            h = f.owners.index(touched)
            if tag[h] != 4:
                left, right = right, left
            a, b = 4, 0
            orient = 1 if h == u else -1
            if clear:
                assert f.fluxes[i][3] == 0
        ids = [left, right]
        rows, coef = meter_rows(a, b, g, alpha, first, clear)
        mat = np.einsum("ij,jkl->ikl", coef, rows)
        ix = np.ix_(ids, ids)
        action[ix] = mat[0]
        unequal[ix] = np.eye(2)
        flow[ix] = orient * g * (law.Q[a] - law.Q[b]) * mat[1]
        settings.append((ids, rows, coef, clear))
    target = f._generator((k,)) - np.diag(f.electric)
    # Oriented charge flux into the second endpoint, in thirds per activation unit.
    q = np.diag([law.Q[w[v]] for w in f.words])
    err = np.linalg.norm(g * action - target, ord=2)
    assert (
        err < 2e-12
        and np.linalg.norm(flow - 1j * (target @ q - q @ target), ord=2) < 2e-12
    )
    return action, flow, unequal, settings


def observe(m, vec):
    return float(np.vdot(vec, m @ vec).real)
