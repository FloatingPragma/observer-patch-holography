"""Certified enclosures of the unedited Hinge Ratio execution."""

from hashlib import sha256
from math import isqrt
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge_corners.kernel import contacts


def radius(homes, steps, unit):
    # Euclidean bound on the full error, hence on every individual word.
    err = Q(0)
    for _ in range(steps):
        err = Q(5, 2) * err + Q(isqrt(15 * homes - 1) + 1, 2 * unit)
    return err


def replay(screen, opening, unit):
    """Use equal slots for the cross-check only. Round the exact rational sends."""
    signs, _, counts = law.settle(screen, opening)
    if np.any(counts != 3):
        raise ValueError("This enclosure needs the unedited launch")
    x = [[2 * unit] * 5 for _ in counts]
    half = Q(1, 2)
    while True:
        send = []
        for a, b, c, i, j in x:
            s = Q(a * a + b * b + c * c + i * i + j * j, 20 * unit * unit)
            z = 2 * (a + b + c + s * (i + j)) / (3 + 2 * s * s)
            out = int((z + half).floor())
            hold = int((s * z + half).floor())
            send.append((out - a, out - b, out - c, hold - i, hold - j))
        send = np.array(send, dtype=object)
        received = send[screen.across, screen.back] * (-signs.astype(object))
        x = np.column_stack([received, -send[:, 4], send[:, 3]])
        yield x
        x = x.tolist()


def release(screen, opening, length, bits=96):
    signs, _, counts = law.settle_one_by_one(screen, opening)
    if np.any(counts != 3) or bits <= 0:
        raise ValueError("Require unedited launch and positive precision")
    q = np.full((screen.n_homes, 3), 2, dtype=object)
    check = (row[:, None, :] for row in replay(screen, opening, 1 << bits))
    return propagate(screen, signs, q, length, bits, check)


def propagate(screen, signs, q, length, bits, check):
    """Five active lanes per corner. The caller supplies the launch and independent replay."""
    scale = 1 << bits
    base = 5 * (q * q).sum(axis=1, keepdims=True) * scale**2
    dest = contacts(screen, False)
    orientation = np.column_stack([signs, np.tile([1, -1], (len(signs), 1))]).astype(
        object
    )
    x = np.repeat(q[:, :, None] * scale, 5, axis=2)
    digest = sha256()
    result = []
    for _ in range(length):
        p = (x * x).sum(axis=(1, 2))[:, None]
        twice = 2 * (base * x[:, :, :3].sum(axis=2) + p * x[:, :, 3:].sum(axis=2))
        den = 3 * base**2 + 2 * p * p
        # Round before the signed transfer. Ties go toward positive infinity.
        out = (2 * base * twice + den) // (2 * den)
        hold = (2 * p * twice + den) // (2 * den)
        send = -x
        send[:, :, :3] += out[:, :, None]
        send[:, :, 3:] += hold[:, :, None]
        x[dest] = send * orientation[:, None, :]
        if np.any(x != next(check)):
            raise ValueError("Independent rounded replay differs")
        digest.update((",".join(f"{v:x}" for v in x.flat) + "\n").encode())
        result.append(x[:, :, :3].copy() * Q(1, scale))
    return np.stack(result), digest.hexdigest(), radius(len(x), length, scale)
