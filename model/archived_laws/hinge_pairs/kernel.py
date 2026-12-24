"""Hinge Pairs. Each repaired side leaves one opposite pair at each corner."""

from hashlib import sha256
import json
from math import lcm
import numpy as np

from ..hinge import law
from ..hinge_corners.kernel import contacts

GAIN = lcm(5, 7, 9)


def check(s, opening, root, rank):
    """Independent gather using vertex names and signed changes after settlement."""
    signs, _, _ = law.settle(s, opening, root=root, rank=rank)
    edited = (signs != opening).astype(int)
    d = 5 + 2 * edited.sum(axis=1)
    valid = np.arange(9)[None, None, :] < d[:, None, None]
    x = (2 + edited + np.roll(edited, 1, axis=1)).astype(object)[:, :, None] * valid
    gather = []
    for k in range(3):
        g = s.across[:, k, None]
        j = s.back[:, k, None]
        same = s.homes[g] == s.homes[:, :, None]
        gather.append(
            (
                g,
                np.where(same.any(axis=2), same.argmax(axis=2), (j + 2) % 3),
                j,
                signs[g, j],
            )
        )
    while True:
        send = (2 * x.sum(axis=2, keepdims=True) * valid - d[:, None, None] * x) * (
            GAIN // d
        )[:, None, None]
        for k, (g, i, j, sgn) in enumerate(gather):
            x[:, :, k] = sgn * send[g, i, j]
        x[:, :, 3] = -np.roll(send[:, :, 4], -1, axis=1)
        x[:, :, 4] = np.roll(send[:, :, 3], 1, axis=1)
        x[:, :, 5::2] = -send[:, :, 6::2]
        x[:, :, 6::2] = send[:, :, 5::2]
        yield x


def packets(s, opening, root, rank):
    signs, (edges, slots), totals = law.settle_one_by_one(
        s, opening, root=root, rank=rank
    )
    counts = [[2] * 3 for _ in range(s.n_homes)]
    for h, k in zip(edges.tolist(), slots.tolist(), strict=True):
        for g, j in ((h, k), (s.across[h, k], s.back[h, k])):
            counts[g][j] += 1
            counts[g][(j + 1) % 3] += 1
    peer, corner, back = contacts(s, False)
    external = (27 * peer + 9 * corner + back).reshape(-1, 5).tolist()
    x = []
    links = []
    for h, q in enumerate(totals.tolist()):
        pairs = q - 3
        d = 5 + 2 * pairs
        for i in range(3):
            start = len(x)
            targets = external[3 * h + i] + [
                start + (k + 1 if k % 2 else k - 1) for k in range(5, d)
            ]
            links.append((targets, signs[h].tolist() + [1, -1] * (1 + pairs)))
            x.extend([counts[h][i]] * d + [0] * (9 - d))
    verifier = check(s, opening, root, rank)
    while True:
        new = [0] * len(x)
        for i, (to, orientation) in enumerate(links):
            d = len(to)
            words = x[9 * i : 9 * i + d]
            twice = 2 * (GAIN // d) * sum(words)
            for dst, sign, value in zip(to, orientation, words, strict=True):
                new[dst] = sign * (twice - GAIN * value)
        x = new
        arrived = np.array(x, dtype=object).reshape(-1, 3, 9)
        if not np.array_equal(arrived, next(verifier)):
            raise AssertionError("Independent pair replay differs")
        yield x, arrived[:, :, :3].copy()


def release(s, opening, length, root=0, rank=None):
    stream = packets(s, opening, root, rank)
    digest = sha256()
    out = []
    for _ in range(length):
        words, external = next(stream)
        digest.update(json.dumps(words, separators=(",", ":")).encode())
        out.append(external)
    return np.stack(out), digest.hexdigest()
