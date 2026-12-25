"""Independent elimination of three-state contacts on the six test openings."""

from itertools import permutations
from random import Random
import numpy as np
from .trial import neighbours


def tables():
    # State 0 starts an equal contact, 1 an unequal one. Both are quiet.
    return [
        (quiet, emit, update)
        for quiet in (0, 4)
        for emit in range(8)
        for update in permutations(range(3))
    ]


def matrix(near, tables, marks):
    """First changed positions for all single launches. Binary calculation only."""
    a = np.asarray(near)
    n = len(near)
    f = np.array([[r[0], r[1]] for r in tables], dtype=np.uint8)
    g = np.array([r[2] for r in tables], dtype=np.uint8)
    k = np.arange(len(tables))[:, None, None, None]
    x = y = np.broadcast_to(np.eye(n, dtype=bool), (len(tables), n, n))
    initial = np.asarray([h in marks for h in range(n)])
    state = np.broadcast_to(
        (initial[:, None] ^ initial[a]).astype(np.uint8), (*x.shape, 3)
    )
    first = np.full(x.shape, 255, dtype=np.uint8)
    for t in range(1, 11):
        d = y[:, :, :, None] ^ y[:, :, a]
        fire = ((f[k, d.astype(np.uint8)] >> state) & 1).astype(bool)
        state = np.where(d, g[k, state], state)
        x, y = y, x ^ np.logical_xor.reduce(fire, axis=3)
        first[(first == 255) & y] = t
    first[:, np.arange(n), np.arange(n)] = 255
    return first


def possible(times):
    """Eliminate edges minimal in both local orders. Ignore absent readings."""
    values = times.copy()
    while True:
        allowed = (values == 255) | (values == values.min(axis=0))
        take = allowed & allowed.T & (values != 255)
        if not take.any():
            return bool((values == 255).all())
        values[take] = 255


def test_choice():
    near = neighbours(1)
    n = len(near)
    required = np.zeros((n, n), dtype=bool)
    for i, links in enumerate(near):
        required[i, links] = True
        for j in links:
            required[i, near[j]] = True
        required[i, i] = False
    rng = Random(46492)
    openings = [
        set(),
        {0},
        {3},
        {8, 9, 22, 32, 35, 36, 73, 79},
        *(set(rng.sample(range(n), 40)) for _ in range(2)),
    ]
    pool = tables()
    responsive = set()
    for marks in openings:
        readings = matrix(near, pool, marks)
        if not marks:
            reference = dict(zip(pool, readings, strict=True))
        if len(marks) == 1:
            h = next(iter(marks))
            for rule, t in zip(pool, readings, strict=True):
                if any(
                    t[i, j] != reference[rule][i, j]
                    for i, j in permutations(near[h], 2)
                ):
                    responsive.add(rule)
        pool = [
            rule
            for rule, t in zip(pool, readings, strict=True)
            if (marks != {3} or rule in responsive)
            and (t[required] != 255).all()
            and possible(t)
        ]
    assert pool == [(4, 5, (0, 2, 1))]
