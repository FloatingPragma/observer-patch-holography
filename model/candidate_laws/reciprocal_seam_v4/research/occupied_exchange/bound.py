"""Two free pentads versus the complete signed ten, using the same calibrated trial."""

from fractions import Fraction as F
from math import factorial, ceil

from ..free_records import split
from ..free_records.box import cli, receipt, DEN
from .cut import solve


def fragment(c, limit):
    ms, idx, inside, degree, cost = split.graph(c, limit)
    _, u = split.trial(inside, list(map(len, inside)), cost, 10**14)
    lower = split.lower(inside, cost, u, limit)
    assert lower >= F(17215, 100000)
    _, z = split.trial(inside, degree, cost, 10**10)
    norm = sum(x * x for x in z)
    potential = F(sum(v * x * x for v, x in zip(cost, z, strict=True)), DEN * norm)
    lap = F(
        sum(
            x * (d * x - sum(z[j] for j in row))
            for x, d, row in zip(z, degree, inside, strict=True)
        ),
        norm,
    )

    def overlap(i):
        val = 0
        for m, x in zip(ms, z, strict=True):
            if m[i]:
                t = list(m)
                t[i] -= 1
                val += x * z[idx[tuple(t)]]
        return F(val, norm)

    return len(ms), potential, lap, overlap(0), overlap(-1)


def read(mounted=False):
    _, row = solve()
    c = tuple(x * x for x in row[1:])
    assert c == (1, 4, 4, 1, 0, 1, 4, 4, 1)
    limit = 36
    n, potential, lap, left, right = fragment(c[:4], limit)
    lower = 2 * F(17215, 100000)
    base = F(sum(c), DEN)
    length, width = 10, 64
    front = 2 * left * F(width, 2 * split.taper(width) - width**2)
    saving = split.gain(right, left, length)
    kinetic = 2 * lap + front - saving
    assert kinetic > 0
    hi = base + 2 * potential + split.HI * kinetic
    shifted = (
        base
        + 2 * potential
        + split.LO * (kinetic + 2 * F(length**2, split.taper(length)))
    )
    assert hi < base + lower < shifted
    span = 10 + 2 * limit + length - 1
    guard = (456 - (2 * width - 2 + span)) // 2
    error = 4 * (32 * split.HI) ** (guard + 1) / factorial(guard + 1)
    m = 22
    k = ceil(DEN * lower)
    window = 96 - 10 - k - m + 2
    loss = split.HI * F(355, 226) ** 2 * (F(2, m * m) + F(4, window * window))
    chance = 1 - (hi - base + loss) / lower - error
    assert chance > 0

    def down(q):
        return (q * 10**7 // 1) / 10**7

    return dict(
        path=receipt(mounted, 0, 456),
        coefficients=list(c),
        cap=limit,
        count=n,
        free_at_least=down(base + lower),
        joined_at_most=-down(-hi),
        shifted_at_least=down(shifted),
        gain_at_least=down(base + lower - hi),
        guard=guard,
        wall_error_below_ten_to_minus_20=error < F(1, 10**20),
        windows=[m, k, window],
        span96_through32_at_least=down(chance),
    )


if __name__ == "__main__":
    cli(read, __file__)
