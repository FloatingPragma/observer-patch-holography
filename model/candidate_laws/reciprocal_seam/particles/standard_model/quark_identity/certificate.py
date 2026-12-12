"""Exact rank lower bound for the measured action using reduction at a split prime."""

from itertools import product

import numpy as np
import sympy as sp

from model.experiments.joined_seam.current_epoch import oriented_cell_frames

from ....openwave.row_12.closed_components.measure import require

P = 1021
I, ROOT3, ROOT5, LOW, HIGH = 374, 32, 106, 285, 158
PAIRS = [(1, 2), (2, 0), (0, 1)]


def wedge(c):
    return np.array(
        [[c[i, k] * c[j, l] - c[i, l] * c[j, k] for k, l in PAIRS] for i, j in PAIRS]
    )


def rank(rows, columns):
    a = np.stack(rows).reshape(len(rows), -1).copy() % P
    n = 0
    pivots = []
    for k in range(a.shape[1]):
        candidates = np.flatnonzero(a[n:, k])
        if not len(candidates):
            continue
        j = int(candidates[0]) + n
        a[[n, j]] = a[[j, n]]
        columns[n], columns[j] = columns[j], columns[n]
        a[n] = a[n] * pow(int(a[n, k]), -1, P) % P
        a[n + 1 :] = (a[n + 1 :] - a[n + 1 :, k, None] * a[n]) % P
        pivots.append(k)
        n += 1
    return n, columns[:n], pivots


def turns():
    require(
        sp.isprime(P)
        and all(
            (x * x - y) % P == 0
            for x, y in [
                (I, -1),
                (ROOT3, 3),
                (ROOT5, 5),
                (LOW, (5 + ROOT5) * pow(2, -1, P)),
                (HIGH, (5 - ROOT5) * pow(2, -1, P)),
            ]
        ),
        "Prime or radical embedding",
    )
    require(LOW * HIGH % P == ROOT5, "Linked positive norms")
    halves = pow(2, -1, P)
    z = (ROOT3 + I) * halves % P
    require(
        pow(z, 12, P) == 1 and all(pow(z, k, P) != 1 for k in (1, 2, 3, 4, 6)), "Angle"
    )
    frames = oriented_cell_frames()

    def axis(col, norm):
        return np.array(
            [
                int((2 * e).expand().subs(sp.sqrt(5), ROOT5))
                * halves
                * pow(norm, -1, P)
                % P
                for e in col
            ],
            dtype=np.int64,
        )

    c0, w0 = np.eye(3, dtype=np.int64), np.eye(2, dtype=np.int64)
    out = []
    for p in range(12):
        v = axis(frames[0][:, p], LOW)
        x, y, a = v
        cross = np.array([[0, -a, y], [a, 0, -x], [-y, x, 0]])
        cp = (c0 - np.outer(v, v) - I * cross) * halves % P
        x, y, a = axis(frames[1][:, p], HIGH)
        wp = (w0 + np.array([[a, x - I * y], [x + I * y, -a]])) * halves % P
        for projector in [cp, wp]:
            require(
                np.array_equal(projector @ projector % P, projector)
                and np.trace(projector) % P == 1,
                "Rank-one port",
            )
        c = (c0 + (z - 1) * cp) % P
        w = (w0 + (pow(z, -1, P) - 1) * wp) % P
        out.append(np.kron(wedge(c) % P, w) % P)
    return out


def power(a, k):
    v = np.eye(len(a), dtype=np.int64)
    for _ in range(k):
        v = v @ a % P
    return v


def certificate(k, chosen=None):
    u = [power(t, k) for t in turns()]
    words = [()] + [(i,) for i in range(12)] + list(product(range(12), repeat=2))
    rows = [np.eye(6, dtype=np.int64)] + u + [u[j] @ u[i] % P for i, j in words[13:]]
    dims = [rank(rows[:n], list(range(n)))[0] for n in (1, 13, 157)]
    require(dims[-1] == 36, "Incomplete local algebra")
    record = {"prime": P, "pulses_per_letter": k, "ranks_at_least": dims}
    if chosen is not None:
        take = [rows[i] for i in chosen]
        require(rank(take, list(chosen))[0] == 36, "Dependent word bank")
        record["independent_words"] = [words[i] for i in chosen]
    return record
