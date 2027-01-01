"""Finite checks for correlated branch spectra and the costs of calibration."""

from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from math import asin, cos, fsum, pi, sin, sqrt


def cycles(perm):
    todo = set(range(len(perm)))
    result = []
    while todo:
        node = min(todo)
        group = []
        while node in todo:
            group.append(node)
            todo.remove(node)
            node = perm[node]
        result.append(group)
    return result


def moment(p):
    """Leading Wick terms of E tr_a(W-UWU*)^p, by power of r."""
    coeff = Counter()
    planar = 0
    colors = list(product((0, 1), repeat=p))
    for sigma in permutations(range(p)):
        inverse = [sigma.index(i) for i in range(p)]
        tau = inverse[1:] + inverse[:1]
        left, right = cycles(sigma), cycles(tau)
        count = len(left) + len(right)
        assert count <= p + 1
        if count != p + 1:
            continue
        planar += 1
        for z in colors:
            marks = [z[sigma[i]] - z[i] for i in range(p)]
            assert all(sum(marks[i] for i in c) == 0 for c in left)
            powers = [sum(z[(i + 1) % p] - z[i] for i in c) for c in right]
            assert powers == [sum(marks[i] for i in c) for c in right]
            if any(marks):
                assert 1 in map(abs, powers)
            else:
                assert not any(powers)
                coeff[p - len(left)] += (-1) ** sum(z)
    assert planar == (1, 2, 5, 14, 42, 132)[p - 1]
    return +coeff if all(v >= 0 for v in coeff.values()) else None


def integral(r):
    """Integrate the smooth trigonometric form by midpoint quadrature."""
    end = asin(sqrt(min(1, r / 2)))
    step = end / 8192
    return (
        4
        * step
        / pi
        * fsum(
            (1 - 2 * sin(x) ** 2 / r) * cos(x) ** 2
            for x in ((i + 0.5) * step for i in range(8192))
        )
    )


def corollary(r):
    """Mejía, Zapata and Botero, equation (22), with c = a/b."""
    if r >= 2:
        return 1 - 1 / (2 * r)
    return ((r + 1) * sqrt((2 - r) * r) + (4 * r - 2) * asin(sqrt(r / 2))) / (
        2 * pi * r
    )


def traces():
    assert Q(3, 8) + Q(9, 16 * 32) <= Q(13, 32)
    for n in (256, 512, 1024):
        for t in (32, (32 + n / 8) / 2, n / 8):
            times = [(1 + (j + 0.5) / n) * t for j in range(n)]
            for h in (4, 8):
                assert 0 < h * t / (2 * n) <= 0.5
                x = fsum(cos(h * s) for s in times)
                y = fsum(sin(h * s) for s in times)
                assert x * x + y * y <= (4 * n / (h * t)) ** 2
            fourth = sorted((cos(2 * s) ** 4 for s in times), reverse=True)
            assert fsum(fourth) / n <= 13 / 32
            for k in (n // 2 - 1, n // 2, n // 2 + 1):
                assert fsum(fourth[:k]) / k <= 13 * n / (32 * k) < 1


def program():
    # One reference copy, full signal and a traceless relative rotation.
    # Haar averaging gives joint density (I+Swap)/(L(L+1)).
    # Subtract I/L^2 to center the program. Tr(Swap)=L and Swap^2=I.
    for size in (2, 4, 16, 256):
        identity = -Q(1, size**2 * (size + 1))
        swap = Q(1, size * (size + 1))
        hs2 = (identity**2 + swap**2) * size**2 + 2 * identity * swap * size
        assert hs2 == (1 - Q(1, size)) / (size * (size + 1))
        overlap = Q(1, size + 1)
        success = 1 - (1 + overlap) / 4
        assert (2 * success - 1) ** 2 <= Q(size - 1, size + 1)
        five = 1 - (1 + 5 * overlap) / 12
        assert five == Q(11, 12) - Q(5, 12 * (size + 1))


def check():
    exact = [{}, {1: 2}, {}, {2: 8, 3: 2}, {}, {3: 40, 4: 24, 5: 2}]
    for p, poly in enumerate(exact, 1):
        assert moment(p) == poly
    traces()
    for offset in range(-3, 4):
        r = 4.0**offset
        assert abs(integral(r) - corollary(r)) < 1e-8
    assert abs(corollary(1) - (0.25 + 1 / pi)) < 1e-14
    assert (corollary(4), corollary(16)) == (7 / 8, 31 / 32)
    assert (1 + corollary(1)) / 2 < 0.9 < (1 + corollary(4)) / 2
    program()
    print("Wick orders 1 to 6 | offsets -3 to 3 | phase and program controls passed")
    print(
        "At half and one cell beyond, limiting sign success:",
        (1 + corollary(1)) / 2,
        15 / 16,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
