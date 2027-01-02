"""Exact checks on the sharp clock, with a mixed basis and lifted energies."""

from fractions import Fraction as Q
from itertools import permutations, product
from math import cos, pi, sin
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def increase(levels):
    z = sum(Q(1, 2**i) for i in levels)
    return Q(sum(levels), len(levels)) - sum(i * Q(1, 2**i) for i in levels) / z


def minimum(n):
    return Q(n - 1, 2) - 1 + Q(n, 2**n - 1)


def block(rotations):
    # Common real coordinates for the rank-two hit plane. Columns record
    # the two energy eigenvectors of each residue in this plane.
    levels = ((0, 6), (1, 4), (2, 5))
    n = len(levels)
    total = spent = prior = 0
    for k, row in enumerate(levels):
        a, b = rotations[k]
        assert a * a + b * b == 1
        for r, e in enumerate(row):
            w = Q(1, 2**e)
            total += w
            prior += w * e
            for index, other in enumerate(levels):
                c, d = rotations[index]
                overlap = (a * c + b * d) ** 2
                for s, f in enumerate(other):
                    prob = overlap if r == s else 1 - overlap
                    spent += w * f * prob / n
    return (spent - prior) / total


def contrast(n):
    assert increase(range(n)) == minimum(n)
    assert Q(n - 1, 2) > minimum(n) > 1
    assert 2 * minimum(n) / n < 1
    for step in (1, n - 1):
        levels = [j * step for j in range(n)]
        assert sorted(i % n for i in levels) == list(range(n))
        assert (increase(levels) == minimum(n)) == (step == 1)
        # At each nonzero integer lag the phases sum to zero, including
        # composite n where some roots have multiplicities.
        for k in range(1, n):
            assert abs(sum(cos(2 * pi * i * k / n) for i in levels)) < 1e-9
            assert abs(sum(sin(2 * pi * i * k / n) for i in levels)) < 1e-9
        x = pi * step / (2 * n)
        ret = (sin(n * x) / (n * sin(x))) ** 2
        direct = (
            sum(cos(2 * x * j) for j in range(n)) ** 2
            + sum(sin(2 * x * j) for j in range(n)) ** 2
        ) / n**2
        assert abs(ret - direct) < 1e-12
        assert (0.405 < ret < 0.407) if step == 1 else (ret < 0.003)
        print(n, "step", step, "half-step return", round(ret, 8))


def check():
    records = run_path(str(HERE / "entropy.py"))["readings"]()
    assert tuple(map(len, records)) == (20, 39)
    for w in records:
        contrast(len(w))
    for n in range(2, 6):
        for lifts in product(range(3), repeat=n):
            e = sorted(k + n * j for k, j in enumerate(lifts))
            cost = increase(e)
            assert cost >= minimum(n)
            assert (cost == minimum(n)) == (e[-1] - e[0] == n - 1)
    eye = (Q(1), Q(0))
    aligned = block((eye,) * 3)
    # Sorted ladders 0,1,2 and 4,5,6 both attain the bound.
    assert aligned == minimum(3)
    for r in permutations([eye, (Q(3, 5), Q(4, 5)), (Q(0), Q(1))]):
        assert block(r) > aligned
    # A rank-one dephasing example. With integer phase labels and signs,
    # |P_ij|²=1/n² in the energy basis, |(1-P)_ij|²=(delta_ij-1/n)².
    for n in range(2, 10):
        mass = [Q(1, 2**i) for i in range(n)]
        delta = sum(
            mass[i] * (j - i) * (Q(1, n * n) + (int(i == j) - Q(1, n)) ** 2)
            for i, j in product(range(n), repeat=2)
        ) / sum(mass)
        assert delta == 2 * minimum(n) / n


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
