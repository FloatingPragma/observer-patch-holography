"""Accelerate the lower, then let either member of its strict pair carry the phase."""

from functools import cache

import numpy as np

from ....electric import CHARGE_THIRDS, swap_term
from . import native_arm as source

SITE = np.arange(66)
HOLDS = 18


@cache
def programme():
    """Compute each occupied-position phase through all electrode and custody swaps."""
    path, _ = source.source()
    tree, _, original, _, _ = source.plan(False, True)
    source.sharp(False, True)
    w = source.fixed.archive()
    if 335 in original or 335 not in w["peers"][333, w["enrolled"][333]]:
        raise ValueError("Missing voltage terminal")
    start = {**original, 335: source.U}
    edges = (*tree, (333, 335))
    prepared = source.launches(False, True)[0]
    route = source.transpose((2669, *path, 335))
    if prepared.labels[2669] != 1 or prepared.labels[2682] != source.U:
        raise ValueError("Unexpected colour or weak reference")
    # Keep one branch per possible occupied site. The common electrode
    # transposition returns all guide labels before dwelling.
    charges = np.asarray(CHARGE_THIRDS)
    sites = list(start)
    index = {x: j for j, x in enumerate(sites)}
    link = {e: k for k, e in enumerate(edges)}
    labels, field = [], []
    for pos in path:
        word = {**prepared.labels, 335: source.U}
        word[path[0]], word[pos] = word[pos], word[path[0]]
        labels.append([word[x] for x in sites])
        flux = source.cuts(edges, start, word)
        field.append([flux[e] for e in edges])
    labels, field = np.array(labels), np.array(field)
    before = labels.copy(), field.copy()

    def squares():
        return np.sum(field*field, axis=1)

    def transfer(i, j):
        a, b = index[i], index[j]
        sign = 1 if (i, j) in link else -1
        k = link[i, j] if sign == 1 else link[j, i]
        field[:, k] += sign*(charges[labels[:, b]]-charges[labels[:, a]])
        labels[:, [a, b]] = labels[:, [b, a]]
        return squares()

    ordinary = squares()
    np.testing.assert_array_equal(ordinary, source.squares(False, True))
    action = sum(transfer(i, j) for i, j in route)
    tilted = squares()
    np.testing.assert_array_equal(np.diff(tilted-ordinary), -6)
    action += sum(transfer(i, j) for i, j in route[::-1])
    np.testing.assert_array_equal(labels, before[0])
    np.testing.assert_array_equal(field, before[1])

    # Coherently move the label, leaving the location intact. Every branch
    # executes the same number of comparisons, waiting at the end as needed.
    conversion, neutral = [], []
    for k in SITE:
        word = dict(zip(sites, labels[k].tolist(), strict=True))
        flux = dict(zip(edges, field[k].tolist(), strict=True))
        moves = source.transpose((2682, *path[:k+1]))
        total = 0
        for i, j in moves:
            e = (i, j) if (i, j) in link else (j, i)
            sign = 1 if e == (i, j) else -1
            step = swap_term(word[i], word[j], sign*flux[e])
            word[i], word[j], flux[e] = step.left, step.right, sign*step.flux
            total += sum(x*x for x in flux.values())
        if (word[path[k]] != source.U or word[2682] != source.L
                or flux != source.cuts(edges, start, word)):
            raise ValueError("Custody did not restore the common field")
        neutral.append(sum(x*x for x in flux.values()))
        conversion.append(total+(131-len(moves))*neutral[-1])
    if len(set(neutral)) != 1:
        raise ValueError("Position-dependent reference")
    for x in (ordinary, tilted, action):
        x.flags.writeable = False
    return ordinary, tilted, action, tuple(neutral), tuple(conversion)


def pulse(n, neutral=False):
    """Fixed zero-pulse compensation followed by the measured n-hold phase."""
    if n not in range(HOLDS+1):
        raise ValueError("Unknown dwell")
    ordinary, tilted, action, _, swap = programme()
    action = action+(np.array(swap) if neutral else 131*ordinary)
    zero = action+HOLDS*ordinary
    raw = action+(HOLDS-n)*ordinary+n*tilted
    delta = raw-zero
    return np.exp(-1j*(delta-delta[0])/108)
