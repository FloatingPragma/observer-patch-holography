"""Dimension certificates for the binary questions on the two paid cycles."""

from fractions import Fraction as Q
from itertools import combinations
from math import comb, gcd


def levels(n, energy):
    gaps = {g % n: g for a, b in combinations(energy, 2) if (g := b - a) > 0 and g % n}
    assert set(gaps) == set(range(1, n))
    # Ratio 1/2 per energy step. For any desired symmetric weights multiply
    # both masses in a conjugate pair by the same positive scale.
    q = {i: Q(1, 2**g) for i, g in gaps.items()}
    f = {i: (1 - q[n - i]) / ((n - 1) * (1 - q[n - i] * q[i])) for i in q}
    for i in f:
        assert f[i] > 0 and f[i] + q[n - i] * f[n - i] == Q(1, n - 1)
    return len(energy)


def signed(n, energy):
    gaps = {(x - y) % n for x in energy for y in energy}
    assert len(gaps) == n


def check():
    for n, r, hot in (
        (20, [0, 1, 2, 9, 19, 34, 45], [0, 1, 2, 3, 6, 10]),
        (39, [0, 6, 13, 49, 85, 87, 110, 138, 154, 183], [0, 1, 2, 4, 13, 18, 33]),
    ):
        d = levels(n, r)
        assert comb(d - 1, 2) < n - 1 <= comb(d, 2)
        signed(n, hot)
        if n == 20:
            # Five levels would have to realize all ten circular distances
            # once, five of them odd.
            assert comb(5, 2) == 10 and all(x * (5 - x) != 5 for x in range(6))
        else:
            assert 6 * 5 + 1 < n
        eps = Q(1, 1000)
        # theta = pi/6 and beta*hbar/T >= 1 give tanh(theta) > 1/3.
        residual = (n - 1) * eps
        assert 3 * residual < Q(n, n - 1) - residual - residual / 3
        for j in range(n):
            assert sum(
                (n * int(i == 0) - 1) * (n * int((i + j) % n == 0) - 1)
                for i in range(n)
            ) == n * (n * int(j == 0) - 1)
        print(
            "Dates, scalar (positive beta), scalar (zero beta), projector",
            n,
            d,
            len(hot),
            n,
        )
    assert gcd(483, 1040) == 1
    assert comb(46, 2) < 1039 <= comb(47, 2)
    assert levels(1040, [*range(32), *range(32, 32 * 34, 32)]) == 65
    print(
        "1040 dates. Scalar dimension between 47 and 65. Sharp binary dimension 1040."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
