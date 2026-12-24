"""Read one signed direction at a time. No questions or products reach the classifier."""

from itertools import product
from functools import cache

import numpy as np

from ..janus import network

PORTS = tuple(network.ports)
AXES = tuple(p for p in PORTS if p < network.opp[p])
PAIRINGS = (0, 2, 4, 6, 8)


def directions(books, channel, report):
    """Strip the opening, launch, incoming copies and all other page fields."""
    start = 3 * channel
    return np.array(
        [
            [
                [
                    network.pole(p.q, getattr(p, report))
                    for p in entry.reply[start : start + 3]
                ]
                for entry in book[2:-1]
            ]
            for book in books
        ],
        dtype=np.int8,
    )


def same_axis(p, q):
    return q in (p, network.opp[p])


OPPOSITE = np.array([network.opp[p] for p in PORTS])
SIDES = np.array([[network.side(i, j) for j in PORTS] for i in PORTS])
CROSS = np.array([[int(not same_axis(i, j)) for j in PORTS] for i in PORTS])
COORDS = np.array(
    [[int(p == i) - int(p == network.opp[i]) for i in AXES] for p in PORTS]
)


def end(i, j, k):
    """Signed direction of (i.j) k and one bit for its length."""
    return network.pole(k, int(SIDES[i, j])) + 12 * CROSS[i, j]


def ends(z):
    """Each label is a pair of boundary vectors. Only 264 pairs occur."""
    a, b, c = np.moveaxis(z, -1, 0)

    def label(i, j, k):
        return np.where(SIDES[i, j] > 0, k, OPPOSITE[k]) + 12 * CROSS[i, j]

    return label(b, c, a), label(a, b, c)


def compare(left, right):
    """Pair a right boundary with the next left boundary in the same book."""
    a = right[:, :-1]
    b = left[:, 1:]
    return SIDES[a % 12, b % 12], a // 12 + b // 12 + CROSS[a % 12, b % 12]


@cache
def alphabet():
    z = np.array(list(product(PORTS, repeat=3)))
    pairs = np.unique(np.stack(ends(z), axis=1), axis=0)
    lookup = np.full((24, 24), -1, dtype=np.int16)
    lookup[tuple(pairs.T)] = np.arange(len(pairs))
    return pairs, lookup


def compress(z):
    return alphabet()[1][ends(z)]


def ordered(z):
    code = compress(z)
    pair = alphabet()[0][code]
    return compare(pair[:, :, 0], pair[:, :, 1])


def totals(z):
    """Six rational coefficients of the rank-three sum in the port frame."""
    return COORDS[z].sum(axis=-2)


@cache
def table():
    """Average over order and all cancellations compatible with a vector sum."""
    triples = list(product(PORTS, repeat=3))
    rows = {}
    for i, j, k in triples:
        key = tuple(COORDS[i] + COORDS[j] + COORDS[k])
        m = rows.setdefault(key, np.zeros((2, 6), dtype=np.int64))
        m[CROSS[i, j]] += SIDES[i, j] * COORDS[k]
    # (a + b/sqrt(5))^T (I + H/sqrt(5)) (c + d/sqrt(5)).
    a, b = np.stack(list(rows.values()), axis=1)
    h = SIDES[np.ix_(AXES, AXES)] - np.eye(6, dtype=np.int64)
    real = (5 * a + b @ h) @ a.T + (b + a @ h) @ b.T
    radical = 5 * (b + a @ h) @ a.T + (5 * a + b @ h) @ b.T
    # The bilinear form is (real + radical/sqrt(5))/5 before averaging.
    vote = np.where(5 * real**2 > radical**2, np.sign(real), np.sign(radical))
    moments = [int((vote * x).sum()) for x in (real, radical)]
    return {k: i for i, k in enumerate(rows)}, vote, moments


def labels(vectors):
    ids = table()[0]
    return np.array([[ids[tuple(x)] for x in v] for v in vectors], dtype=np.int16)


def summed(vectors):
    v = labels(vectors)
    return table()[1][v[:, :-1], v[:, 1:]]


def sensors(books):
    x = directions(books, 0, "x")
    y = directions(books, 0, "y")
    b = directions(books, 1, "y")
    return (
        ordered(x),
        summed(totals(x)),
        ordered(y),
        summed(totals(y)),
        ordered(b)[0],
        labels(totals(y)),
    )


def banks(only=None):
    from . import trial, clock

    for name, start, source in (
        ("central", 14620000, clock.CENTRES),
        ("toggle", 14621000, clock.CENTRES ^ 8),
    ):
        if only is not None and name != only:
            continue
        batch = trial.Batch(1, start)
        records = []
        for i in range(80):
            v = 1 << i
            books = batch.book(opening=0, launch=(v, source ^ v))
            records.append(sensors(books))
        yield name, source, batch, records
