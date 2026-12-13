"""Necessary angular comparison, allowing unknown stationary radial axes."""

from fractions import Fraction as F
import sympy as sp


def center(values):
    return tuple(3 * x - sum(values) for x in values)


def power(vector):
    return center([x * x for x in vector])


def coordinates(vector):
    if sum(vector) != 0 or not any(vector):
        raise ValueError("Need a nonzero, balanced contact triple")
    norm = sum(x * x for x in vector)
    return [F(x * x, norm) - F(1, 3) for x in vector[:2]]


def panel(launches, arrivals):
    return sp.Matrix(
        [
            [1, *coordinates(x), *coordinates(y)]
            for x, y in zip(launches, arrivals, strict=True)
        ]
    )


def check(points):
    out = []
    for i, tx in enumerate(("signed", "square", "work_loss")):
        for j, rx in enumerate(("signed", "square"), 3):
            s = [d[i] for d in points]
            r = [d[j] for d in points]
            m = panel(s, r)
            assert m.shape == (5, 5) and m.det() != 0
            inverse = m.inv()
            assert inverse * m == sp.eye(5)
            bound = max(sum(map(abs, row)) for row in inverse.tolist())
            assert bound < 81
            # A reorientation preserving the whole local metric must pass.
            rotated = [(2 * z, 2 * x, 2 * y) for x, y, z in s]
            assert panel(s, rotated).rank() <= 3
            out.append(
                dict(
                    launch=tx,
                    arrival=rx,
                    determinant=str(m.det()),
                    inverse_row_sum_bound=str(bound),
                    rows=[list(map(str, row)) for row in m.tolist()],
                )
            )
    return out
