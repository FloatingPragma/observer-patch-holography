"""What the exterior of one late home can recover after calibration."""

from dataclasses import dataclass
from functools import lru_cache

from flint import fmpz_mat
import numpy as np

from . import link_single, turn_reader


def exact(a, k):
    if np.any(a % k):
        raise ValueError("Nonintegral comparison")
    return a // k


@dataclass
class Calibration:
    peer: np.ndarray
    slot: np.ndarray
    sign: np.ndarray
    order: np.ndarray
    gain: int

    def aligned(self, books):
        return books[:, self.peer[:, None], self.slot] * self.sign[self.peer, None]


def calibrate(prefix, contrast):
    response = turn_reader.recover(contrast)
    peer = response.mate
    slot = response.slots()
    sign = np.sign(prefix[0, :, 0])
    if not sign.all() or np.any(sign[peer] != -sign):
        raise ValueError("Bad sign calibration")
    x = prefix[0].sum(axis=-1).reshape(-1, 3)
    y = (sign[peer] * prefix[1, peer].sum(axis=-1)).reshape(-1, 3)
    values = {link_single.scale(a, b) for a, b in zip(x, y, strict=True)} - {None}
    if len(values) != 1:
        raise ValueError("No common gain")
    gain = values.pop()
    p = turn_reader.P
    parity = np.where(response.turn == gain % p, 1, -1)
    if np.any((response.turn - parity * gain) % p) or 2 * gain % p == 0:
        raise ValueError("Unknown turn order")
    return Calibration(peer, slot, sign, parity[::3].astype(object), gain)


def outside(c, book, choice, lanes):
    """Output at a requested home only uses reports from other homes."""
    b = c.peer[lanes]
    side = 3 * (b // 3) + (b + choice) % 3
    r = c.peer[side]
    if np.any(r // 3 == lanes // 3) or np.any(b // 3 == lanes // 3):
        raise ValueError("Erased record needed")
    q = c.slot[lanes]
    t = c.slot[side[:, None], q]
    other = c.sign[r, None] * book[1:, r[:, None], t]
    adjust = c.gain * (book[:-1, side[:, None], q] - book[:-1, b[:, None], q])
    return c.sign[lanes, None] * (other + adjust), int(np.count_nonzero(adjust))


def read(c, book, lanes):
    """Two ways round the erasure. Only one outgoing reply is needed per mean."""
    first, wrong = outside(c, book, 1, lanes)
    second, _ = outside(c, book, -1, lanes)
    if not np.array_equal(first, second):
        raise ValueError("Exterior copies disagree")
    target = c.peer[lanes]
    replies = c.sign[target, None] * book[2:, target[:, None], c.slot[lanes]]
    g = c.gain
    means = exact(replies + g * first[:-1], 2 * g).reshape(len(replies), -1, 3, 3)
    if np.any(means != means[:, :, :1]):
        raise ValueError("Inconsistent local means")
    return first.reshape(len(first), -1, 3, 3), means[:, :, 0], wrong


def turn(a, order):
    return order[:, None] * (np.roll(a, 1, axis=-1) - np.roll(a, -1, axis=-1))


def divisors(gain, order, total, m):
    left = m[2:] - gain**2 * m[:-2]
    right = (
        total[2:]
        + gain**2 * (total[:-2] - 6 * m[:-2])
        + 2 * gain * turn(m[1:-1], order)
    )
    out = []
    for a, b in zip(left.transpose(1, 0, 2), right.transpose(1, 0, 2), strict=True):
        j = np.flatnonzero(a)
        if not len(j):
            if np.any(b):
                raise ValueError("Inconsistent sequence")
            out.append(None)
            continue
        d, r = divmod(b.flat[j[0]], a.flat[j[0]])
        if r or d < 5 or np.any(d * a != b):
            raise ValueError("No local divisor")
        out.append(int(d))
    return out


@lru_cache(maxsize=6)
def metric(r, order):
    """Adjugate of the Gram matrix for constant copies and their signed turns."""
    identity = np.eye(3, dtype=int)
    k = order * (np.roll(identity, 1, axis=0) - np.roll(identity, -1, axis=0))
    gram = fmpz_mat(np.block([[r * identity, k], [-k, r * identity]]).tolist())
    scale = int(gram.det())
    if scale <= 0:
        raise ValueError("Singular comparison")
    return (
        np.array(
            [[int(v) for v in row] for row in (scale * gram.inv()).tolist()],
            dtype=object,
        ),
        scale,
    )


def energy(x, m, order, gain, d):
    """From two neighbouring sums. Report in the same integer units as x."""
    b = d[None, :, None] * m - x.sum(axis=2)
    other = exact(b[1:], gain) - 2 * turn(m[:-1], order)
    pair = np.concatenate([b[:-1], other], axis=2)
    internal = np.zeros(pair.shape[:2], dtype=object)
    one = 0
    for i, degree in enumerate(d):
        r = degree - 3
        adj, scale = metric(int(r), int(order[i]))
        z = pair[:, i]
        internal[:, i] = exact(((z @ adj) * z).sum(axis=1), scale)
        one += int(np.count_nonzero(r * internal[:, i] != (z[:, :3] ** 2).sum(axis=1)))
    external = (x[:-1] ** 2).sum(axis=(2, 3))
    return external + internal, one, int(np.count_nonzero(internal))
