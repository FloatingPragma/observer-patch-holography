"""Hinge Votes. Retain the shared initial failure at each corner."""

import numpy as np
from flint import fmpq as Q
from ..hinge import law
from ..hinge_ratio.enclosure import propagate
from ..hinge_ratio.kernel import scatter


def launch(s, opening, root):
    """Each corner records its initial product before the first reversal."""
    vote = [1] * s.n_corners
    for home, words in zip(s.homes.tolist(), opening.tolist(), strict=True):
        for i, x in zip(home, words, strict=True):
            vote[i] *= x
    q = np.array([[2 + int(vote[i] < 0) for i in row] for row in s.homes], dtype=object)
    signs, _, _ = law.settle_one_by_one(s, opening, root=root)
    return signs, q


def independent(s, opening, root, unit):
    """Recover the initial failure from the parity of repairs. Gather by corner names."""
    signs, (h, k), _ = law.settle(s, opening, root=root)
    ends = s.homes[h[:, None], (k[:, None] + np.arange(2)) % 3]
    counts = np.bincount(ends.ravel(), minlength=s.n_corners)
    q = 2 + counts[s.homes] % 2
    x = np.repeat(q[:, :, None].astype(object), 5, axis=2)
    if unit is None:
        x *= Q(1)
        base = 5 * (q * q).sum(axis=1)
    else:
        x *= unit
        base = 5 * (q * q).sum(axis=1).astype(object) * unit**2
    links = []
    for i in range(3):
        other = s.across[:, i, None]
        lane = s.back[:, i, None]
        same = s.homes[other] == s.homes[:, :, None]
        slot = np.where(same.any(axis=2), same.argmax(axis=2), (lane + 2) % 3)
        links.append((other, lane, slot, signs[other, lane].astype(object)))
    while True:
        send = []
        for row, p in zip(x, base, strict=True):
            y = scatter(row, int(p))
            if unit is not None:
                y = [[int((v + Q(1, 2)).floor()) for v in group] for group in y]
            send.append(y)
        send = np.array(send, dtype=object)
        for i, (h, k, corner, b) in enumerate(links):
            x[:, :, i] = b * send[h, corner, k]
        x[:, :, 3] = -np.roll(send[:, :, 4], -1, axis=1)
        x[:, :, 4] = np.roll(send[:, :, 3], 1, axis=1)
        yield x


def release(s, opening, length, root=0, bits=96):
    signs, q = launch(s, opening, root)
    return propagate(
        s, signs, q, length, bits, independent(s, opening, root, 1 << bits)
    )
