"""Ordinary first visits measured by terminal service records on two finite geometries."""

from collections import deque

import numpy as np
from scipy.fft import dstn, idstn

from .. import transport


def distances(car):
    neighbours = [set() for _ in range(car.cells)]
    for a, b in car.external:
        neighbours[a // 12].add(b // 12)
        neighbours[b // 12].add(a // 12)
    distance = {0: 0}
    todo = deque([0])
    while todo:
        a = todo.popleft()
        for b in sorted(neighbours[a] - distance.keys()):
            distance[b] = distance[a] + 1
            todo.append(b)
    return distance


def native_probability(car, start, steps):
    p = (np.arange(car.n) < 12).astype(float)
    for _ in range(steps):
        # The measured half exchange holds or transfers with equal probability.
        p = (
            p + np.sum(np.where(car.table >= 0, p[car.table], 0), axis=1) / car.degree
        ) / 2
        p[:12] = 1
    return float(p[start])


def native_walk(car, start, steps, n, rng):
    pos = np.full(n, start, dtype=int)
    for _ in range(steps):
        choices = rng.integers(car.degree[pos])
        move = (rng.random(n) < 0.5) & (pos >= 12)
        pos = np.where(move, car.table[pos, choices], pos)
    return pos < 12


def adjacent_start(car):
    return next(b for a, b in car.external if a < 12)


def cube_field(B):
    """Seven-site receiver in the open cube; all six boundary charges coincide by symmetry."""
    side = 2 * B - 1
    q = np.zeros((side,) * 3)
    c = B - 1
    for axis in range(3):
        for sign in (-1, 1):
            at = [c] * 3
            at[axis] += sign
            q[tuple(at)] = 1
    eig = 2 - 2 * np.cos(np.pi * np.arange(1, side + 1) / (side + 1))
    green = idstn(
        dstn(q, type=1)
        / (eig[:, None, None] + eig[None, :, None] + eig[None, None, :]),
        type=1,
    )
    p = green / green[c + 1, c, c]
    h = np.pad(p, 1)
    delta = (
        6 * p
        - h[:-2, 1:-1, 1:-1]
        - h[2:, 1:-1, 1:-1]
        - h[1:-1, :-2, 1:-1]
        - h[1:-1, 2:, 1:-1]
        - h[1:-1, 1:-1, :-2]
        - h[1:-1, 1:-1, 2:]
    )
    assert (
        np.max(abs(delta[q == 0])) < 2e-12
        and np.max(abs(p[q > 0] - 1)) < 1e-13
        and abs(p[c, c, c] - 1) < 1e-13
    )
    return p


def cube_walk(B, offset, n, rng):
    pos = np.broadcast_to(offset, (n, 3)).copy()
    hits = 0
    while len(pos):
        # Holding in the monitored half pulse leaves first-hit-before-exit unchanged.
        axis = rng.integers(3, size=len(pos))
        pos[np.arange(len(pos)), axis] += 2 * rng.integers(2, size=len(pos)) - 1
        inside = (pos * pos).sum(1) <= 1
        hits += int(inside.sum())
        pos = pos[~inside & (np.abs(pos).max(1) < B)]
    return hits


def survey():
    rng = np.random.default_rng(19134100)
    n = 2**16
    material = {}
    for level in (0, 1):
        car = transport.federation(level)
        d = distances(car)
        starts = [adjacent_start(car), 12 * next(i for i in sorted(d) if d[i] == 2)]
        for start in starts:
            for t in (8, 32, 128):
                p = native_probability(car, start, t)
                material[f"{car.cells}/{start}/{t}"] = dict(
                    owners=car.cells,
                    port=start,
                    hops=d[start // 12],
                    steps=t,
                    predicted=p,
                    hits=int(native_walk(car, start, t, n, rng).sum()),
                    enrolled=n,
                )
    charts = {}
    for B in (8, 24, 64):
        p = cube_field(B)
        c = B - 1
        for x in (2, 3, 4, 6, 8, 12, 16, 24):
            if x >= B:
                continue
            record = dict(radius=x, p=float(p[c + x, c, c]), outer=B)
            if (B == 8 and x in (2, 4, 6)) or (B == 24 and x in (3, 6)):
                record.update(hits=cube_walk(B, (x, 0, 0), 2**15, rng), enrolled=2**15)
            charts[f"{B}/{x}"] = record
    return dict(native=material, coordinate_chart=charts)
