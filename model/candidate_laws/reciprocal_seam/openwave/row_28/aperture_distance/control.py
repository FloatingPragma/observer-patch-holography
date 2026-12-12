"""Exact aperture experiment from four relays. The fifth is kept for a check."""

from fractions import Fraction as F
from itertools import combinations
from math import isqrt
import json
from pathlib import Path
import sympy as sp

HERE = Path(__file__).resolve().parent


def root(x):
    """These controls have rational square roots."""
    y = F(isqrt(x.numerator), isqrt(x.denominator))
    if y * y != x:
        raise ValueError("this exact control requires rational square roots")
    return y


def pairs(n):
    return list(combinations(range(n), 2))


def distance(i, j, table):
    return table[tuple(sorted((i, j)))]


def reduce(obs):
    """Use only openings, frequency ratios and one length. No coordinates."""
    a, b = obs["at_send"], obs["at_return"]
    count = len(obs["relay"])
    A = {ij: F(x) for ij, x in zip(pairs(count), a, strict=True)}
    B = {ij: F(x) for ij, x in zip(pairs(count), b, strict=True)}
    S = [F(x) * F(f) * F(g) for x, f, g in obs["relay"]]
    if (
        count < 4
        or F(obs["length_at_return"]) <= 0
        or any(not 0 < F(x) <= 1 or min(F(f), F(g)) <= 0 for x, f, g in obs["relay"])
    ):
        raise ValueError("positive distance, angles and frequencies required")
    if any(not 0 < x <= 1 for x in (*A.values(), *B.values())):
        raise ValueError("need distinct valid directions")
    for i, j in pairs(count):
        if i == 0 or (i, j) == (1, 2):
            continue
        if (
            A[i, j] * B[0, i] * B[0, j] * A[0, 1] * A[0, 2] * B[1, 2]
            != B[i, j] * A[0, i] * A[0, j] * B[0, 1] * B[0, 2] * A[1, 2]
        ):
            raise ValueError("inconsistent angular cross ratios")
    # Squared waist chord divided by timelike chord squared.
    ds = {(i, j): root(A[i, j] * B[i, j] / (S[i] * S[j])) for i, j in pairs(count)}
    mat = sp.Matrix(4, 4, lambda i, j: 0 if i == j else distance(int(i), int(j), ds))
    # Non-degenerate tetrahedron in Euclidean three-space.
    gram = sp.Matrix(3, 3, lambda i, j: (mat[i, 3] + mat[j, 3] - mat[i, j]) / 2)
    if not gram.is_positive_definite:
        raise ValueError("need a non-coplanar tetrahedron")
    w = mat.inv() * sp.ones(4, 1)
    C = F(sum(w) / 2)
    bary = [F(x / sum(w)) for x in w]
    if C < 1:
        raise ValueError("negative curvature outside this branch")
    # Recover the ratio of the launch to the arrival aperture distance.
    e = root(B[0, 1] * B[0, 2] * A[1, 2] / (A[0, 1] * A[0, 2] * B[1, 2]))
    T = 4 * S[0] * F(obs["length_at_return"]) ** 2 * e
    for j in range(4, count):
        if 2 * C * sum(bary[i] * ds[i, j] for i in range(4)) != 1:
            raise ValueError("extra flash misses the recovered sphere")
    return dict(
        corrected_products=list(map(str, S)),
        chord_squares=[str(ds[i]) for i in pairs(count)],
        centre=list(map(str, bary)),
        C=str(C),
        timelike_chord_squared=str(T),
        Lambda=str(12 * (C - 1) / T),
    )


def dot(u, v):
    return sum(
        a * b * (-1 if i == 0 else 1) for i, (a, b) in enumerate(zip(u, v, strict=True))
    )


def diff(u, v):
    return tuple(a - b for a, b in zip(u, v, strict=True))


def tilt(u, axis):
    assert not u[axis]
    return tuple(F(5, 4) * a if i != axis else F(3, 4) for i, a in enumerate(u))


def observe(flat=False, moving=True):
    """Construct local spectral and angular data by Lorentzian projection."""
    # Radius 5. The de Sitter control has waist radius 3.
    e, f = (F(3), F(0)) if flat else (F(15, 4), F(25, 4))
    p = (-e, 0, 0, 0, f)
    q = (e, 0, 0, 0, f)
    up, uq = (
        ((F(1), 0, 0, 0, 0),) * 2
        if flat
        else ((F(5, 4), 0, 0, 0, F(-3, 4)), (F(5, 4), 0, 0, 0, F(3, 4)))
    )
    if moving:
        up = tilt(up, 1)
        uq = tilt(uq, 2)
    dirs = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (F(-1, 3), F(-2, 3), F(-2, 3)), (0, 0, -1)]
    relays = [(F(0), 3 * x, 3 * y, 3 * z, 0 if flat else 4) for x, y, z in dirs]
    launch = []
    arrival = []
    relay = []
    for i, v in enumerate(relays):
        w = (F(1), 0, 0, 0, 0)
        if moving:
            w = (
                (F(5, 4), F(1, 2), F(-1, 2), F(1, 4), 0)
                if i == 3
                else tilt(w, next(j for j in (2, 3, 1) if v[j] == 0))
            )
        for pos, vel in [(p, up), (q, uq), (v, w)]:
            assert dot(vel, vel) == -1 and (
                flat or (dot(pos, pos) == 25 and dot(pos, vel) == 0)
            )
        u = diff(v, p)
        z = diff(q, v)
        assert dot(u, u) == dot(z, z) == 0
        a, b, c, d = -dot(u, up), -dot(z, uq), -dot(u, w), -dot(z, w)
        assert min(a, b, c, d) > 0
        launch.append((u, a))
        arrival.append((z, b))
        relay.append(list(map(str, (-dot(u, z) / (2 * c * d), c / a, d / b))))

    def openings(entries):
        return [
            str(-dot(x, y) / (2 * a * b)) for (x, a), (y, b) in combinations(entries, 2)
        ]

    return dict(
        at_send=openings(launch),
        at_return=openings(arrival),
        relay=relay,
        length_at_return=str(arrival[0][1]),
    )


def record():
    results = []
    for flat in [False, True]:
        for moving in [False, True]:
            example = observe(flat, moving)
            solution = reduce(example)
            assert F(solution["Lambda"]) == (0 if flat else F(3, 25))
            results.append(
                dict(flat=flat, moving=moving, observations=example, recovered=solution)
            )
    return results


if __name__ == "__main__":
    print(json.dumps(record(), indent=2))
