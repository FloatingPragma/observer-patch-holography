"""Explicit words for a path of stations. Each root has one private leaf."""

from math import sqrt
from operator import index

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from .contact import BASIS, PHASE_DENOMINATOR, RATE

BLANK = (0, 0)
# Independent charge table for the word replay.
THIRDS = (0, 1, 1, 1, 0, -3)


def charge(label):
    return THIRDS[abs(label)] * (1 if label >= 0 else -1)


def fluxes(word, background):
    """Solve the boundary constraints with the same exterior as all vacancies."""
    leaves, trunk = [], []
    total = 0
    for root, leaf in word:
        leaves.append(-charge(leaf))
        total += charge(root) + charge(leaf)
        if len(trunk) < len(word) - 1:
            trunk.append(background[len(trunk)] + total)
    if total:
        raise ValueError("This source requires zero net charge")
    return tuple(leaves), tuple(trunk)


def transitions(word, enabled, live, background, gain, carry):
    leaves, trunk = fluxes(word, background)
    yield word, sum(e*e for e in leaves + trunk) / PHASE_DENOMINATOR
    for i in enabled:
        root, leaf = word[i]
        if root == -leaf:
            for j in (BASIS[1:] if root == 0 else (0,)):
                yield word[:i] + ((j, -j),) + word[i+1:], -gain / sqrt(10)
    if live:
        # Compare whole stations or omit the leaf exchange as a control.
        yield word, RATE
        (a, u), (b, v) = word[-2:]
        if carry:
            u, v = v, u
        yield word[:-2] + ((b, u), (a, v)), -RATE


def release(background, enabled, live=False, gain=RATE):
    """Return one fixed exposure and the complete launched support."""
    if len(background) != 1 + int(live):
        raise ValueError("Supply the central field and each active transport field")
    starts = [((j, 0), (-j, 0)) + (BLANK,) * int(live) for j in BASIS]
    return sector(starts, background, enabled, live, gain)


def sector(starts, background, enabled, live=True, gain=RATE, carry=True):
    """Close the specified sharp inputs under each allowed local comparison."""
    enabled = tuple(enabled)
    size = 1 + len(background)
    if size < 2 or not starts or any(len(w) != size for w in starts):
        raise ValueError("Supply one oriented field per link")
    if len(set(enabled)) != len(enabled) or not set(enabled) <= set(range(size)):
        raise ValueError("Each side contact may appear once")
    lookup = {word: i for i, word in enumerate(starts)}
    if len(lookup) != len(starts):
        raise ValueError("The launch words must be distinct")
    words = list(starts)
    entries = []
    for i, word in enumerate(words):
        for other, value in transitions(word, enabled, live, background, gain, carry):
            if other not in lookup:
                lookup[other] = len(words)
                words.append(other)
            entries.append((lookup[other], i, value))
    rows, cols, data = zip(*entries, strict=True)
    h = coo_matrix((data, (rows, cols)), shape=(len(words),)*2).tocsr()
    return words, h


def pulse(h, counts):
    t = index(counts)
    if t < 0:
        raise ValueError("Use a nonnegative matched count")
    source = np.zeros(h.shape[0], complex)
    source[0] = 1 / sqrt(2)
    source[1:11] = 1j / sqrt(20)
    return expm_multiply(-1j*t*h, source)


def detect(amplitudes, label=-5):
    """All-empty projection after the last centre pulse. Retain the complement."""
    if label not in BASIS[1:]:
        raise ValueError("Select one member of the pair")
    arm = amplitudes[:11]
    results = []
    for sign in (1, -1):
        block = []
        for phase in (1, 1j, -1, -1j):
            final = arm[0]*phase / sqrt(2)
            for i, j in enumerate(BASIS[1:], 1):
                final -= 1j * (sign if label == j else 1) * arm[i] / sqrt(20)
            block.append(abs(final)**2)
        results.append(block)
    return np.array(results)
