"""First charge-changing matching and two registered contact controls."""

from ....electric import CHARGE_THIRDS as Q, swap_term
from fractions import Fraction


def pattern(g, x):
    z, low = x
    return {j: 1 if j in z else -3 if j in low else 0 for j in g}


def count(m, q):
    # A gradient on a matching has integral voltage drops. Ground at 0.
    f = m.exact[:, 1]
    ops = [
        ((1 << i) | (1 << j), (q[j] - q[i]) * (f[i] - f[j]) % m.den)
        for i, j in sorted(m.graph.edges)
        if q[i] != q[j]
    ]

    def walk(offset, mask, voltage):
        n = 0
        for k in range(offset, len(ops)):
            used, x = ops[k]
            if used & mask:
                continue
            t = (voltage + x) % m.den
            assert t != 0
            n += 1 + walk(k + 1, mask | used, t)
        return n

    return walk(0, 0, 0)


def stock(s, q):
    return dict(zip(s, ({-3: 5, 0: 4, 1: 1}[v] for v in q), strict=True))


def pack(x):
    return tuple(tuple(i for i, k in x.items() if Q[k] == v) for v in (1, -3))


def cross(x, a, b, flux):
    r = swap_term(x.get(a, 0), x.get(b, 0), flux)
    x[a], x[b] = r.left, r.right
    return r.flux


def bank(m, x):
    # Raw levels 4,3,0 divided by 18. All moves involutively extended.
    start = m.work(pack(x))
    paid = 0
    for a, b, before in [(16, 12, 0), (0, 16, -1)]:
        if x.get(a) != 1 or x.get(b, 0) != 0:
            break
        below = (12,) if a == 16 else (12, 16)
        assert before == -sum(Q[x.get(j, 0)] for j in below)
        after = cross(x, a, b, before)
        paid += after**2 - before**2
        assert m.work(pack(x)) == start + Fraction(paid, 18)
    if x.get(3) == 4 and not x.get(0, 0):
        assert cross(x, 3, 0, 0) == 0
    assert m.work(pack(x)) == start + Fraction(paid, 18)
    return paid
