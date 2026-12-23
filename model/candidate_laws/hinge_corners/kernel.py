"""Hinge Corners. Five exchanges at each corner after the ordinary Hinge repair."""

import json
from hashlib import sha256
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen


def contacts(s, straight):
    """For each send name its destination home, corner and return slot."""
    peer, corner, back = (np.empty((s.n_homes, 3, 5), dtype=int) for _ in range(3))
    h = np.arange(s.n_homes)
    for i in range(3):
        peer[:, i, :3], back[:, i, :3] = s.across, s.back
        corner[:, i, :3] = i if straight else (s.back + np.arange(3) + 1 - i) % 3
        for k, step in ((3, 1), (4, -1)):
            peer[:, i, k], corner[:, i, k], back[:, i, k] = h, (i + step) % 3, 7 - k
    return peer, corner, back


def checked(s, opening, root, rank, straight):
    """Vector replay uses vertex names, final sign changes and a pull per lane."""
    signs, _, _ = law.settle(s, opening, root=root, rank=rank)
    edits = (signs != opening).astype(int)
    start = 2 + edits + np.roll(edits, 1, axis=1)
    x = np.repeat(start[:, :, None].astype(object), 5, axis=2)
    gather = []
    for k in range(3):
        g = s.across[:, k, None]
        j = s.back[:, k, None]
        equal = s.homes[g] == s.homes[:, :, None]
        slot = np.where(equal.any(axis=2), equal.argmax(axis=2), (j + 2) % 3)
        if straight:
            slot = np.broadcast_to(np.arange(3), slot.shape)
        gather.append((g, slot, j, signs[g, j]))
    while True:
        send = 2 * np.sum(x, axis=2, keepdims=True) - 5 * x
        for k, (g, slot, j, sign) in enumerate(gather):
            x[:, :, k] = send[g, slot, j] * sign
        x[:, :, 3] = -np.roll(send[:, :, 4], -1, axis=1)
        x[:, :, 4] = np.roll(send[:, :, 3], 1, axis=1)
        yield x


def release(level, seed, steps, root=0, reverse=False, straight=False):
    """Execute every local send. Only external receipts enter the books."""
    s = Screen(level)
    rank = np.arange(s.n_corners)[::-1] if reverse else None
    return prepared(s, law.opening(s, seed), steps, root, rank, straight)


def prepared(s, opening, steps, root=0, rank=None, straight=False):
    """Same local execution on an explicitly prepared opening."""
    signs, (edges, slots), _ = law.settle_one_by_one(s, opening, root=root, rank=rank)
    check = checked(s, opening, root, rank, straight)
    counts = [[2] * 3 for _ in range(s.n_homes)]
    for h, k in zip(edges.tolist(), slots.tolist(), strict=True):
        for g, j in ((h, k), (s.across[h, k], s.back[h, k])):
            counts[g][j] += 1
            counts[g][(j + 1) % 3] += 1
    peer, corner, back = contacts(s, straight)
    destinations = (15 * peer + 5 * corner + back).reshape(-1, 5).tolist()
    orientations = [row + [1, -1] for row in signs.tolist() for _ in range(3)]
    x = [q for home in counts for q in home for _ in range(5)]
    digest = sha256()
    books = []
    for _ in range(steps):
        new = [None] * len(x)
        for i, (to, sgn) in enumerate(zip(destinations, orientations, strict=True)):
            words = x[5 * i : 5 * i + 5]
            total = 2 * sum(words)
            for value, dst, sign in zip(words, to, sgn, strict=True):
                new[dst] = sign * (total - 5 * value)
        x = new
        arrived = np.array(x, dtype=object).reshape(-1, 3, 5)
        if not np.array_equal(arrived, next(check)):
            raise AssertionError("Replay mismatch")
        digest.update(json.dumps(x, separators=(",", ":")).encode())
        books.append(arrived[:, :, :3].copy())
    return s, np.stack(books), digest.hexdigest()
