"""Hinge on a screen of any level.

One sign per side, read with opposite sign by its two homes. A corner vote is
the product of the signs met while circling the corner once. The repair walks
a tree of corners from its leaves to its root and reverses the side toward the
parent at every corner whose vote is -1. Every sign written leaves one count at
both homes of the side. Those counts start a packet wave: a home receives three
integers, returns to each neighbour twice the sum minus three times what that
neighbour sent, with the side's sign.

The settlement and the wave are those of the 20-home reference run, with
every list replaced by an array. `test_hinge.py` replays the two reference
openings word for word.
"""

import numpy as np

MASK = (1 << 64) - 1


def splitmix(seed, count):
    """Portable 64-bit stream: output i of SplitMix64 started at seed."""
    with np.errstate(over="ignore"):
        z = np.uint64(seed & MASK) + np.arange(1, count + 1, dtype=np.uint64) * np.uint64(0x9E3779B97F4A7C15)
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        return z ^ (z >> np.uint64(31))


def opening(screen, seed):
    """A sign for every side from the seed: +1 where the top bit of the draw is clear."""
    h, k = screen.sides()
    value = np.where(splitmix(seed, len(h)) >> np.uint64(63), -1, 1).astype(np.int8)
    return place(screen, h, k, value)


def place(screen, h, k, value):
    signs = np.zeros((screen.n_homes, 3), dtype=np.int8)
    signs[h, k] = value
    signs[screen.across[h, k], screen.back[h, k]] = -value
    assert np.all(signs != 0)
    return signs


def votes(screen, signs):
    """The product of the signs around every corner."""
    minus = np.bincount(screen.homes.ravel(), weights=(signs < 0).ravel(), minlength=screen.n_corners)
    return np.where(minus.astype(np.int64) % 2, -1, 1).astype(np.int8)


def tree(screen, root=0, rank=None):
    """Breadth-first tree of corners. Neighbours are taken in increasing rank."""
    a, b = screen.corner_links()
    n = screen.n_corners
    if rank is not None:
        rank = np.asarray(rank)
        keep = np.lexsort((rank[b], a))
        a, b = a[keep], b[keep]
    start = np.searchsorted(a, np.arange(n + 1))
    parent = np.full(n, -1, dtype=np.int64)
    depth = np.full(n, -1, dtype=np.int64)
    depth[root] = 0
    order = [np.array([root], dtype=np.int64)]
    while True:
        front = order[-1]
        counts = start[front + 1] - start[front]
        index = np.repeat(start[front], counts) + (np.arange(counts.sum()) - np.repeat(np.cumsum(counts) - counts, counts))
        child, source = b[index], np.repeat(front, counts)
        fresh = depth[child] < 0
        child, source = child[fresh], source[fresh]
        if not len(child):
            break
        _, first = np.unique(child, return_index=True)
        first.sort()
        child, source = child[first], source[first]
        parent[child], depth[child] = source, len(order)
        order.append(child)
    assert np.all(depth >= 0)
    return parent, order


def settle(screen, signs, target=None, root=0, rank=None):
    """Reverse the side toward the parent wherever a corner's vote misses its target.

    Returns the settled signs, the reversed sides as (home, side number) in the
    order they are written, and the count of sign writes at every home.
    """
    if target is None:
        target = np.ones(screen.n_corners, dtype=np.int8)
    parent, order = tree(screen, root, rank)
    wrong = votes(screen, signs) != target
    for layer in order[:0:-1]:
        np.logical_xor.at(wrong, parent[layer], wrong[layer])
    assert not wrong[root], "the targets cannot all be met on this screen"
    sequence = np.concatenate(order[::-1])
    sequence = sequence[wrong[sequence]]
    h, k = screen.slot(sequence, parent[sequence])
    signs = signs.copy()
    signs[h, k] *= -1
    g, j = screen.across[h, k], screen.back[h, k]
    signs[g, j] *= -1
    assert np.array_equal(votes(screen, signs), target)
    deposits = 3 + np.bincount(np.concatenate([h, g]), minlength=screen.n_homes)
    return signs, (h, k), deposits.astype(np.int64)


def start(screen, deposits):
    """Every home's three first receipts are its own count of sign writes."""
    return np.repeat(np.asarray(deposits)[:, None], 3, axis=1)


def step(screen, signs, words, exact=True):
    """One round of the packet wave.

    With exact=True the words are integers and grow by a factor of three a
    round. With exact=False they are divided by three, so the sum of their
    squares is constant.
    """
    out = signs * (2 * words.sum(axis=1, keepdims=True) - 3 * words)
    if not exact:
        out = out / 3
    new = np.empty_like(out)
    new[screen.across, screen.back] = out
    return new


def means(words):
    """What a home reads in a round: the mean of its three receipts."""
    return words.sum(axis=1) / 3
