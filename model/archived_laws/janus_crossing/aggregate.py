"""Likelihood after summing each field word. The 24 states are possible end vectors."""

from functools import cache
from itertools import product

import numpy as np

from . import field


def kernel():
    """Dot products of possible ends, including the two length factors."""
    p = np.arange(24)
    i, j = np.ix_(p % 12, p % 12)
    degree = field.CROSS[i, j] + p[:, None] // 12 + p[None, :] // 12
    return (
        field.SIDES[i, j]
        * np.array([1.0, 1 / np.sqrt(5.0), 0.2, 0.2 / np.sqrt(5.0)])[degree]
    )


@cache
def weights():
    ids = field.table()[0]
    groups = np.zeros((len(ids), 24, 24), dtype=np.int64)
    for i, j, k in product(field.PORTS, repeat=3):
        value = tuple(field.COORDS[i] + field.COORDS[j] + field.COORDS[k])
        groups[ids[value], field.end(j, k, i), field.end(i, j, k)] += 1
    mass = groups.sum(axis=(1, 2))
    conditional = groups / mass[:, None, None]
    dot = kernel()
    return (
        mass,
        conditional.sum(axis=1),
        (1 + dot) @ conditional,
        (1 - dot) @ conditional,
    )


def log_likelihood(masks, labels):
    """All candidates at once. Omit only factors common to the candidates."""
    _, start, plus, minus = weights()
    count = masks.shape[0]
    w = np.repeat(start[labels[:, 0], None, :], count, axis=1)
    for pos, index in enumerate(labels[:, 1:].T):
        same = masks[:, :, pos].T > 0
        w = np.where(same[:, :, None], w @ plus[index], w @ minus[index])
    weights_by_home = w.sum(axis=2)
    logs = np.full_like(weights_by_home, -np.inf)
    np.log(weights_by_home, out=logs, where=weights_by_home > 0)
    return logs.sum(axis=0)


def winner(scores):
    """Refuse a numerical tie, even after allowing for roundoff on every path."""
    best = int(np.argmax(scores))
    if scores[best] == -np.inf:
        return ()
    margin = scores[best] - 1.0e-8
    return tuple(np.flatnonzero(scores >= margin))


def classify(masks, readings):
    counts = dict(correct=0, wrong=0, tie=0, impossible=0)
    for i, labels in enumerate(readings):
        found = winner(log_likelihood(masks, labels))
        if not found:
            key = "impossible"
        elif len(found) > 1:
            key = "tie"
        elif found[0] == i:
            key = "correct"
        else:
            key = "wrong"
        counts[key] += 1
    return counts
