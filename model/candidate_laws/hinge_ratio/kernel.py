"""Hinge Ratio. The current local square weights retained lanes in a reflection."""

from flint import fmpq as F
from hashlib import sha256
import numpy as np

from ..hinge import law
from ..hinge_corners.kernel import contacts


def scatter(x, launch):
    """Three rows. The first three entries of each row are incoming contacts."""
    if launch <= 0:
        raise ValueError("A positive launch is required")
    r = len(x[0]) - 3
    s = sum(a * a for row in x for a in row) * F(1, launch)
    w = [1] * 3 + [s] * r
    norm = 3 + r * s * s
    replies = []
    for row in x:
        twice = 2 * sum(a * b for a, b in zip(row, w, strict=True)) / norm
        replies.append([twice * b - a for a, b in zip(row, w, strict=True)])
    return replies


def reduced(s, opening, root, rank):
    """Independent settlement, six-register update and balance from boundary transfers."""
    signs, _, _ = law.settle(s, opening, root=root, rank=rank)
    edits = (opening != signs).astype(int)
    q = (2 + edits + np.roll(edits, 1, axis=1)).astype(object)
    r = (2 + 2 * edits.sum(axis=1)).astype(object)[:, None]
    p0 = (r + 3) * (q * q).sum(axis=1, keepdims=True)
    total = p0.copy()
    a, b = q, np.zeros_like(q)
    x = np.repeat(q[:, :, None], 3, axis=2)
    gather = []
    for k in range(3):
        h = s.across[:, k, None]
        back = s.back[:, k, None]
        same = s.homes[h] == s.homes[:, :, None]
        slot = np.where(same.any(axis=2), same.argmax(axis=2), (back + 2) % 3)
        gather.append((h, back, slot, signs[h, back].astype(object)))
    while True:
        weight = total * F(1) / p0
        local = r * a + np.roll(b, 1, axis=1) - np.roll(b, -1, axis=1)
        twice = 2 * (x.sum(axis=2) + weight * local) / (3 + r * weight**2)
        send = twice[:, :, None] - x
        a, b = b, weight * twice - a
        for k, (h, back, slot, sign) in enumerate(gather):
            x[:, :, k] = sign * send[h, slot, back]
        total = total + (x * x - send * send).sum(axis=(1, 2))[:, None]
        yield x, a, b, total


def release(s, opening, steps, root=0, rank=None):
    """Execute every local repair and send. Return only received words and a digest."""
    signs, (homes, sides), counts = law.settle_one_by_one(
        s, opening, root=root, rank=rank
    )
    q = [[2, 2, 2] for _ in counts]
    for i, k in zip(homes, sides, strict=True):
        for h, lane in ((i, k), (s.across[i, k], s.back[i, k])):
            q[h][lane] += 1
            q[h][(lane + 1) % 3] += 1
    d = (5 + 2 * (counts - 3)).tolist()
    launch = [size * sum(v * v for v in row) for size, row in zip(d, q, strict=True)]
    x = [[[F(v)] * size for v in row] for size, row in zip(d, q, strict=True)]
    peer, corner, back = contacts(s, False)
    replay = reduced(s, opening, root, rank)
    digest = sha256()
    book = []
    for _ in range(steps):
        new = [[[None] * size for _ in range(3)] for size in d]
        for h, inputs in enumerate(x):
            replies = scatter(inputs, launch[h])
            for i, row in enumerate(replies):
                for k, v in enumerate(row):
                    if k < 5:
                        j = peer[h, i, k]
                        sign = int(signs[h, k]) if k < 3 else (1 if k == 3 else -1)
                        new[j][corner[h, i, k]][back[h, i, k]] = sign * v
                    else:
                        new[h][i][k + 1 if k % 2 else k - 1] = v if k % 2 else -v
        x = new
        received, a, b, total = next(replay)
        for h, rows in enumerate(x):
            square = 0
            for i, row in enumerate(rows):
                expected = [a[h, i] - b[h, (i + 1) % 3], a[h, i] + b[h, (i - 1) % 3]]
                expected += [a[h, i] - b[h, i], a[h, i] + b[h, i]] * ((d[h] - 5) // 2)
                if row[:3] != received[h, i].tolist() or row[3:] != expected:
                    raise ValueError("Difference between local and reduced send")
                square += sum(v * v for v in row)
                digest.update(
                    (
                        ",".join(
                            f"{int(v.numerator):x}/{int(v.denominator):x}" for v in row
                        )
                        + "\n"
                    ).encode()
                )
            if square != total[h, 0]:
                raise ValueError("Local transfer balance failed")
        book.append(received.copy())
    return np.stack(book), digest.hexdigest()
