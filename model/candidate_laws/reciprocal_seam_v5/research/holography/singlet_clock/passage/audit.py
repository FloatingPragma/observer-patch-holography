"""Check the two-charge reduction on a full five-charge cone using ordinary Collider words."""

from itertools import combinations

import numpy as np
from scipy.linalg import expm

from .. import replay
from . import leading, phase, transfer, wave

LOWER = tuple(combinations(range(5), 3))
START = np.array([[5 if i in a else 1 for i in range(5)] for a in LOWER])


def full(offset, *, pair=False, distance=9, monitors=None):
    """Propagate all 20,020 words. Three lowers and two equal uppers occupy seats 4 to 8."""
    words = []
    for sites in combinations(range(14), 5):
        row = np.full((10, 14), 4, dtype=int)
        row[:, sites] = START
        words.append(row)
    stock = np.vstack(words)
    assert len(stock) == 20020
    # The unseen left four have charge +4. The right end field is offset-3.
    q = np.asarray(replay.stored()["charges"])[stock]
    f = offset+4+q.cumsum(axis=1)[:, :-1]
    turns = transfer.table()
    powers = 6**np.arange(13, -1, -1, dtype=np.int64)
    code = stock @ powers
    order = np.argsort(code)
    links = []
    for k in range(13):
        a, b = stock[:, k:k+2].T
        other = code+(b-a)*(powers[k]-powers[k+1])
        swap = order[np.searchsorted(code[order], other)]
        assert np.array_equal(code[swap], other)
        stay, move = turns[9+f[:, k], a, b].T
        links.append((stay[:, None], move[:, None], swap))
    x = np.eye(len(stock), 10, dtype=complex)
    plan = wave.schedule()
    times = leading.cone()+4
    result = []
    for step in range(1, 21):
        group = plan.groups[(step-1) % 4]
        hold = [i for i in range(13) if i+4 not in group]
        x *= turns[9+f[:, hold], 4, 4, 0].prod(axis=1)[:, None]
        for k in group:
            if k >= 4:
                stay, move, swap = links[k-4]
                x = stay*x+(move*x)[swap]
        if monitors is not None:
            for site, record in monitors.items():
                if step <= len(record):
                    occupied = stock[:, site-4] != 4
                    x[occupied != record[step-1]] = 0
        if pair and step == plan.crossings[7, distance-1]:
            mask = np.array([3+distance, 4+distance])
            outside = np.delete(stock, mask, axis=1)
            columns = []
            for order_pair in ((1, 5), (5, 1)):
                ix = np.flatnonzero((stock[:, mask] == order_pair).all(axis=1))
                ix = ix[np.argsort(outside[ix] @ powers[2:])]
                columns.append(x[ix])
            return np.einsum("aji,bjk->abik", np.conj(columns), columns)
        if step == times[len(result)]:
            label = stock[:, 5+len(result)]
            result.append([x.conj().T @ (x*(label[:, None] == a)) for a in (5, 1, 4)])
    return np.array(result)


def prefix_matrix(offset):
    """Apply the left three sets, followed by terminal pair effects on all ten inputs."""
    prefix = np.eye(10, dtype=complex)
    fields = offset+4+np.cumsum(np.where(START == 5, -3, 1), axis=1)
    lookup = {tuple(w): i for i, w in enumerate(START)}
    for group in wave.schedule().groups[:3]:
        h = np.diag((fields[:, :3]**2).sum(axis=1)/108)
        for k in group:
            if 4 <= k < 7:
                flipped = START.copy()
                flipped[:, [k-4, k-3]] = START[:, [k-3, k-4]]
                h += np.pi/4*(np.eye(10)-np.eye(10)[[lookup[tuple(w)] for w in flipped]])
        prefix = expm(-1j*h) @ prefix
    return prefix


def reduced(offset):
    prefix = prefix_matrix(offset)
    matrices = {pair: phase.effects(offset, *pair) for pair in ((5, 5), (1, 1), (1, 5))}
    out = np.zeros((9, 3, 10, 10), dtype=complex)
    for i, a in enumerate(START):
        for j, b in enumerate(START):
            if np.array_equal(a[:3], b[:3]):
                block = matrices[tuple(sorted(a[-2:]))]
                out[:, :, i, j] = block[:, :, int(a[3] > a[4]), int(b[3] > b[4])]
    return prefix.conj().T @ out @ prefix
