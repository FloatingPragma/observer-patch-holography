"""Arithmetic of the lossless nine-door bench. No Janus wave is assumed."""
from fractions import Fraction
from math import gcd, lcm

import numpy as np


def scale(door):
    """Smallest multiple of the incoming denominator giving equal integer sums."""
    if len(door) != 9:
        raise ValueError("Nine incoming signed amounts required")
    base = lcm(*(x.denominator for x in door))
    return base * (9 // gcd(9, int(sum(door)*base)))


def balance(door, *, reverse=False):
    """Execute individual transfers at the smallest local refinement."""
    unit = scale(door)
    incoming = [int(x*unit) for x in door]
    offer = incoming.copy()
    order = range(8, -1, -1) if reverse else range(9)
    while True:
        combined = [a+b for a, b in zip(incoming, offer, strict=True)]
        high = max(order, key=combined.__getitem__)
        low = min(order, key=combined.__getitem__)
        if combined[high]-combined[low] < 2:
            if len(set(combined)) != 1:
                raise ArithmeticError("Nonuniform residue")
            return tuple(Fraction(x, unit) for x in offer)
        offer[high] -= 1
        offer[low] += 1


def contacts(level):
    """Borrow only the complete trivalent graph from the public atlas."""
    from ...candidate_laws.janus import network

    near = network.levels()[level][0].across.tolist()
    for i, row in enumerate(near):
        if len(set(row)) != len(row) or len(row) != 3 or i in row or any(i not in near[j] for j in row):
            raise ValueError("Need three reciprocal neighbours")
    return near


def witnesses(near):
    """Nonzero entries per column of A^n modulo three, using integer walks."""
    n = len(near)
    out = np.eye(n, dtype=np.int64)
    for _ in range(n):
        out = out[near].sum(axis=1) % 3
    return np.count_nonzero(out, axis=0).tolist()


def exchange(near, packets, *, reverse=False):
    """A fixed wiring of the bench. Each side carries three ordered amounts."""
    if len(packets) != len(near):
        raise ValueError("One incoming list per home")
    answers = [balance(row, reverse=reverse) for row in packets]
    incoming = []
    for i, neighbours in enumerate(near):
        row = []
        for j in neighbours:
            k = near[j].index(i)
            row.extend(answers[j][3*k:3*k+3])
        incoming.append(tuple(row))
    return incoming


if __name__ == "__main__":
    from collections import Counter

    for level in (0, 1):
        chart = contacts(level)
        print(len(chart), "homes, nonzero counts and multiplicities", Counter(witnesses(chart)))
