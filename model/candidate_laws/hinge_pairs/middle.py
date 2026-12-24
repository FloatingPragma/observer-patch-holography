"""An isolated missing delivery using two outside groups and only the paired transmissions."""

import numpy as np
from .byte_reader import P, inv, inverse


def middle(mate, a, left, right):
    """Solve for many outside pairs together. Each row is a complete delivery."""
    n = len(mate) // 3
    if left.shape != right.shape or left.ndim != 2 or left.shape[1] != len(mate):
        raise ValueError("Missing complete outside groups")
    x, z = left.astype(np.int64), right.astype(np.int64)
    shift = (z * inverse(a[mate]) - a * x) % P
    # The first n unknowns are common values now. The other n are one delivery later.
    # Express each as slope times one root, plus an offset for each requested group.
    slope = np.zeros(2 * n, dtype=np.int64)
    offset = np.zeros((2 * n, len(x)), dtype=np.int64)
    slope[0] = 1
    todo = [0]
    root = None
    while todo:
        node = todo.pop()
        i = node % n
        for lane in range(3 * i, 3 * i + 3):
            if node < n:
                other = n + mate[lane] // 3
                scale = a[lane]
                bias = shift[:, lane]
            else:
                peer = mate[lane]
                other = peer // 3
                scale = inv(a[peer])
                bias = -scale * shift[:, peer]
            m = scale * slope[node] % P
            b = (scale * offset[node] + bias) % P
            if slope[other] == 0:
                slope[other], offset[other] = m, b
                todo.append(other)
            elif m != slope[other] and root is None:
                root = (offset[other] - b) * inv(m - slope[other]) % P
    if root is None or not slope.all():
        raise ValueError("Outside reports leave a tie")
    values = (slope[:, None] * root + offset) % P
    sent = values[:n].T.repeat(3, axis=1)
    following = values[n:].T.repeat(3, axis=1)
    if np.any((following[:, mate] - sent * a - shift) % P):
        raise ValueError("Incompatible outside reports")
    return ((sent - x) * a % P)[:, mate]
