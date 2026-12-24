"""Normalize authored ordinary packets. No access to deposit metadata or transmitter state."""

from fractions import Fraction as F

from ..issued import actuator
from .causal.books import archive


def load():
    """Read both actuator columns for each distinct entry before using any digit."""
    raw = archive()
    entries = [actuator.read(entry) for entry in raw["entries"]]
    table = [((i, j), ((p, s),)) for i, j, p, s in entries]
    return raw, table


def lanes(book, h, width, n):
    signed = {}
    q = marks = 0
    for offset, ((i, j), ((port, s),)) in enumerate(book, 1):
        assert h in (i, j)
        if port == 11:
            k = j if i == h else i
            z = s if i == h else -s
            q += int(signed.get(k) != z)
            signed[k] = z
        marks += int(port == 9)
        if marks == 6:
            break
    assert marks == 6 and len(signed) == 3
    js = tuple(sorted(signed))
    raw = {(h, j): [] for j in js} | {(j, h): [] for j in js}
    for k in range(offset, len(book), width):
        ij, ((_, sign),) = book[k]
        v = 0
        for edge, ((p, s),) in book[k : k + width]:
            assert edge == ij and s == sign
            v = 12 * v + s * p
        raw[ij].append((v, k + width))

    def unpack(edge):
        xs = raw[edge]
        assert len(xs) in (n + 2, n + 4)
        normal = xs[:4] + xs[-(n - 4) :]
        return [(F(x, 3**t), p) for t, (x, p) in enumerate(normal, 1)]

    def seq(inward):
        cols = [unpack((j, h) if inward else (h, j)) for j in js]
        return [tuple(x for x, _ in row) for row in zip(*cols, strict=True)], [
            max(p for _, p in row) for row in zip(*cols, strict=True)
        ]

    rx, clock = seq(True)
    tx, out = seq(False)
    assert all(clock[t] < out[t + 1] for t in range(n - 1))
    return (
        js,
        tuple(-signed[j] for j in js),
        [(F(q),) * 3] + rx,
        [None] + tx,
        [offset] + clock,
    )


def books(table, ids):
    out = [[] for _ in range(20)]
    for ix in ids:
        line = table[ix]
        for h in line[0]:
            out[h].append(line)
    return out


def mean(xs):
    return sum(xs) / 3
