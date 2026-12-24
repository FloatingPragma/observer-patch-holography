"""Synthesize settled openings with uniform transfer from observed signs."""

from itertools import product
from flint import fmpz_mat
import numpy as np


def incoming(s, first):
    b = np.zeros((s.n_homes, s.n_homes), dtype=int)
    b[np.arange(len(b))[:, None], s.across] = np.sign(first[:, 0, :]).astype(int)
    if np.any(b + b.T):
        raise ValueError("Non-complementary contact")
    return b


def frames(b):
    # A switched sign matrix is D B D. Its all-ones vector pulls back to diag(D).
    n = len(b)
    r, den, rank = fmpz_mat((b @ b + np.eye(n, dtype=int)).tolist()).rref()
    rows = r.tolist()[:rank]
    pivots = [next(i for i, v in enumerate(row) if v) for row in rows]
    free = sorted(set(range(n)) - set(pivots))
    if not free:
        return 0, []
    if len(free) > 20:
        raise ValueError("Large kernel needs further constraints")
    if any(row[k] != den for row, k in zip(rows, pivots, strict=True)):
        raise ValueError("Unexpected pivot")
    result = []
    for tail in product((1, -1), repeat=len(free) - 1):
        v = np.ones(n, dtype=int)
        v[free[1:]] = tail
        for row, k in zip(rows, pivots, strict=True):
            z = -sum(row[i] * int(v[i]) for i in free)
            if abs(z) != den:
                break
            v[k] = int(z // den)
        else:
            result.append(tuple((v * v[0]).tolist()))
    return len(free), sorted(result, reverse=True)


def direct(b):
    """Try every sign frame at Level 0. Check the actual second balance separately."""
    if len(b) != 20:
        raise ValueError("Exhaustive control is for twenty homes")
    h, k = np.nonzero(b)
    p = k.reshape(20, 3)
    back = np.array(
        [[np.flatnonzero(p[j] == i)[0] for j in row] for i, row in enumerate(p)]
    )
    found = []
    for start in range(0, 2**19, 4096):
        bits = np.arange(start, start + 4096)[:, None]
        v = (1 - 2 * ((bits >> np.arange(19, -1, -1)) & 1)).astype(np.int16)
        signs = v[:, :, None] * b[h, k].astype(np.int16).reshape(20, 3) * v[:, p]
        sent = (2 * signs.sum(axis=-1, keepdims=True, dtype=np.int16) - 5 * signs) ** 2
        equal = (sent[:, p, back].sum(axis=-1) == sent.sum(axis=-1)).all(axis=1)
        found.extend(map(tuple, v[equal].tolist()))
    return found
