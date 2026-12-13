"""Read a six-contact circulation directly and by an unfolded pair coordinate."""

from collections import defaultdict
from fractions import Fraction as F
from math import sqrt

from ..pivot_gate.circuit import Word, circuit

RING = (4, 7, 6, 9, 11, 8)
ARM = (4, 0, 3, 1)


def stations(g):
    import networkx as nx

    assert nx.is_path(g, RING + RING[:1]) and nx.is_path(g, ARM)
    assert set(ARM[1:]).isdisjoint(RING)


def oriented(j, side):
    """Lower at left or right of one occupied edge, flux from the original double."""
    d = j + side
    f = tuple(3 * ((d + 5 - k) // 6) for k in range(6))
    assert sum(f) == 3 * d
    return ((j + 1 - side) % 6, (j + side) % 6, f)


def energy(n):
    """Gaussian integer numerators scaled by 2^(2n) after n periods."""
    bank = {0: (1, 0)}
    for k in range(2 * n):
        nxt = defaultdict(lambda: [0, 0])
        for j, (x, y) in bank.items():
            other = j + 1 if (j + k) % 2 == 0 else j - 1
            nxt[j][0] += x + y
            nxt[j][1] += y - x
            nxt[other][0] += x - y
            nxt[other][1] += x + y
        bank = nxt
    total = F(0)
    ms = F(0)
    norm = F(0)
    for j, (x, y) in bank.items():
        p = F(x * x + y * y, 2 ** (4 * n))
        ms += p * (j // 2) ** 2
        norm += p
        for side in (0, 1):
            f = oriented(j, side)[2]
            total += p * sum(s * s for s in f) / 36
    assert norm == 1 and total >= ms / 6 - F(1, 3)
    return total, ms


def direct(n, gamma=0):
    """Use the original two-link circuit. No unwrapped label in its input."""
    v = {oriented(0, 0): -1 / sqrt(2), oriented(0, 1): 1 / sqrt(2)}
    for k in range(2 * n):
        for m in range(1 - k % 2, 6, 2):
            i, j = (m - 1) % 6, (m + 1) % 6
            out = defaultdict(complex)
            for (u, c, f), a in v.items():

                def label(site):
                    return 4 if site == u else 5 if site == c else 0

                word = Word(label(i), label(m), label(j), f[i], f[m])
                for z, b in circuit(word).items():
                    field = list(f)
                    field[i], field[m] = int(z.f), int(z.g)
                    tags = {z.left: i, z.middle: m, z.right: j}
                    out[tags.get(4, u), tags.get(5, c), tuple(field)] += a * b
            v = out
        if k % 2 and gamma:
            from cmath import exp

            v = {
                word: a * exp(-1j * gamma * sum(x * x for x in word[2]))
                for word, a in v.items()
            }
    assert abs(sum(abs(a) ** 2 for a in v.values()) - 1) < 1e-11
    return sum(abs(a) ** 2 * sum(k * k for k in f) / 18 for (u, c, f), a in v.items())


def report():
    rows = []
    for n in [0, 1, 2, 4, 8, 16, 32, 64]:
        e, m = energy(n)
        assert abs(direct(n) - float(e)) < 2e-10
        rows.append(
            dict(
                periods=n,
                electric_work=float(e),
                mean_square_cell=float(m),
                lower=max(0.0, (1 - 1 / sqrt(2)) * n * n / 6 - 1 / 3),
            )
        )
    return rows


def dwell(stops=(1, 2, 4, 8, 16, 32, 64, 128, 256, 512), gamma=1 / 108):
    """One diagonal phase on each complete list. No turning phase inside a list."""
    import numpy as np

    # Rows are occupied edges j. Columns refer to the initial lower choice.
    radius = 2 * max(stops) + 2
    ix = np.arange(-radius, radius)
    v = np.zeros((len(ix), 2), dtype=complex)
    v[radius, :] = [-1 / sqrt(2), 1 / sqrt(2)]
    d = ix[:, None] + (np.array([[0, 1]]) + ix[:, None]) % 2
    squares = sum((3 * ((d + 5 - k) // 6)) ** 2 for k in range(6))
    phase = np.exp(-1j * gamma * squares)
    out = []
    for t in range(1, max(stops) + 1):
        for a in (slice(None), slice(1, -1)):
            x = v[a].reshape((-1, 2, 2))
            x[:] = ((1 - 1j) * x + (1 + 1j) * x[:, ::-1, :]) / 2
        v *= phase
        if t in stops:
            p = abs(v) ** 2
            assert abs(p.sum() - 1) < 1e-12
            out.append(
                dict(
                    periods=t,
                    work=float((p * squares).sum() / 18),
                    odd=float(np.sum(abs(v[:, 0] - v[:, 1]) ** 2) / 2),
                )
            )
    return out
