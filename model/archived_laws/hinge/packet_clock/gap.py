"""An unnumbered Hinge journal clock. Each row is a separate observer."""

from math import comb
import numpy as np


def predict(prefix, length, bits):
    """Stride-two finite differences. Only the observer axis is batched."""
    a = np.asarray(prefix, dtype=object)
    if bits < 1 or a.ndim != 2 or a.shape[1] != 2 * bits or length < 2 * bits:
        raise ValueError("Need two initial sums per bit")
    # Use arbitrary integers outside the small experimental widths.
    mod = 1 << bits
    dtype = np.int64 if bits <= 24 else object
    out = np.empty((len(a), length), dtype=dtype)
    out[:, : 2 * bits] = (a % mod).astype(dtype)
    weights = np.array(
        [(-1) ** (bits - i + 1) * comb(bits, i) for i in range(bits)], dtype=dtype
    )
    for t in range(2 * bits, length):
        out[:, t] = out[:, t - 2 * bits : t : 2] @ weights % mod
    return out


def shifted(prefix, offset, length, bits):
    """Newton interpolation on both subsequences, without iterating across the gap."""
    if offset < 0 or bits < 1 or len(prefix) != 2 * bits:
        raise ValueError("Invalid origin or precision")
    mod = 1 << bits
    columns = []
    for side in range(2):
        row = [int(x) % mod for x in prefix[side::2]]
        start = []
        while row:
            start.append(row[0])
            row = [(b - a) % mod for a, b in zip(row, row[1:])]
        columns.append(start)
    return tuple(
        sum(comb(t // 2, j) * x for j, x in enumerate(columns[t % 2])) % mod
        for t in range(offset, offset + length)
    )


def lift(prefix, later, bits):
    """Search one more bit at a time. Never enumerate a long horizon."""
    if bits < 7 or len(prefix) != 2 * bits or len(later) != 16:
        raise ValueError("Incorrect clock windows")
    candidates = range(128)
    for k in range(7, bits + 1):
        m = 1 << k
        matches = []
        for d in candidates:
            trial = shifted(prefix[: 2 * k], d, 16, k)
            if sum(x != int(y) % m for x, y in zip(trial, later, strict=True)) <= 1:
                matches.append(d)
        # A same-book reading has at most one class modulo 2**(k-6).
        if not matches or len({d % (m // 64) for d in matches}) > 1:
            return -1
        candidates = matches + [d + m for d in matches]
    shift = matches[0] % (1 << (bits - 6))
    return shift if shift in matches else -1


def count(prefix, later, bits):
    """Return unique shifts within one substitution. Minus one is a refusal."""
    if bits < 7 or np.shape(later) != (len(prefix), 16):
        raise ValueError("Need at least seven bits and sixteen later sums")
    if bits > 12:
        return np.array(
            [lift(a, b, bits) for a, b in zip(prefix, later, strict=True)], dtype=object
        )
    size = 1 << (bits - 6)
    table = predict(prefix, size + 15, bits)
    obs = (np.asarray(later, dtype=object) % (1 << bits)).astype(table.dtype)
    windows = np.lib.stride_tricks.sliding_window_view(table, 16, axis=1)
    ok = np.count_nonzero(windows != obs[:, None, :], axis=2) <= 1
    return np.where(ok.sum(axis=1) == 1, ok.argmax(axis=1), -1)
