"""Exact finite controls for VISIBILITY.md. No matrix diagonalizations."""

from fractions import Fraction as Q
from math import ceil, factorial


def check_residues(ratios, count):
    """One upward line per residue, paired with its Gibbs reverse.

    ratios[m] is the negative/positive weight ratio for that line.
    Reverse order of keys gives the other line in the same residue.
    """
    assert len(ratios) in (count, count - 1)
    for ratio, reverse in zip(ratios, reversed(ratios), strict=True):
        assert 0 < ratio < 1
        weight = (1 - reverse) / (count * (1 - ratio * reverse))
        partner = (1 - ratio) / (count * (1 - ratio * reverse))
        assert weight > 0 and weight + reverse * partner == Q(1, count)


def differences(residues, modulus):
    """Lift in the given order. Pick one actual positive gap for each residue."""
    levels = []
    gaps = {}
    for r in residues:
        x = r
        if levels:
            x += modulus * ((levels[-1] - r) // modulus + 1)
            assert x > levels[-1]
        for y in levels:
            gaps.setdefault((x - y) % modulus, x - y)
        levels.append(x)
    return gaps


def singer():
    basis = (0, 8, 11, 24, 28, 33, 34, 70, 72, 84)
    assert {(a - b) % 91 for a in basis for b in basis} == set(range(91))
    even = [2 * x for x in basis]
    odd = [x + 1 for x in even]
    gaps = differences(even + odd[::-1], 182)
    assert set(gaps) == set(range(1, 182))
    assert len(differences(even + odd, 182)) < 181
    # Zero has its own diagonal contribution. Check the other 181
    # residues at one rational Gibbs ratio per energy step.
    check_residues([Q(1, 2) ** gaps[r] for r in range(1, 182)], 182)
    d = 2 * len(basis)
    assert (d - 1) * (d - 2) // 2 < 177 - 1 and 182 >= 177
    print("177 dates, no visibility floor, exact dimension", d)


def half_steps(r, s):
    """Exact half-grid check at q=1/4, hence sqrt(q)=1/2."""
    size = r * s
    q = Q(1, 4)
    mult = [ceil(q ** (-i)) for i in range(r)]
    assert sum(mult) <= s
    low = [q**i for i in range(r)]
    high = [2 * q ** (r * j) for j in range(1, s + 1)]
    z = sum(g * x for g, x in zip(mult, low, strict=True)) + sum(high)
    ratios = [y / x for y in high for x in reversed(low)]
    assert ratios == [Q(1, 2) * q**j for j in range(size)]
    check_residues(ratios, size)
    # ||B|| <= sqrt(main) + sqrt(error) by the DFT and Frobenius bounds.
    main = s * z / (size * (1 - q**size))
    error = main / s * sum(g * x**2 for g, x in zip(mult, low, strict=True))
    error *= sum((Q(1, 2) * q ** (size - r * j)) ** 2 for j in range(1, s + 1))
    assert main + error < 2 and 4 * main * error < (2 - main - error) ** 2
    print("Half-grid dates", size, "dimension", sum(mult) + s, "visibility > 1/2")


def cold():
    n = 177
    h = Q(1, 60)
    a = 900
    assert Q(22, 7) ** 2 < 10
    assert a * h == 15
    assert sum(Q(15**j, factorial(j)) for j in range(31)) > 3_000_000
    # Uniform obstruction to d <= n when ||A||^2 <= 2.
    assert (n - 1) / (n * (1 - 10 * h**2)) + Q(4 * n, 3_000_000) < 1
    # q = exp(-a(n-1)/n) < 1/4. The one-row construction costs n+1.
    assert a * (n - 1) > 15 * n and 1 + Q(1, 2) / (1 - Q(1, 4)) < 2
    print("177 dates, a=900, visibility >= 1/2, exact dimension", n + 1)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    singer()
    half_steps(3, 60)
    cold()
