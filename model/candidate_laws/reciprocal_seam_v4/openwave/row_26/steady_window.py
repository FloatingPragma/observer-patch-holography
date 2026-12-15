"""Shortest finite age distribution for the steady central exchange score."""

import json
from pathlib import Path
from functools import lru_cache
from itertools import permutations
import numpy as np
from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly
from . import steady_source as s


def shifted(poly, n):
    """Multiply by a palindromic factor, returning only the first half."""
    d = n - poly.degree()

    def at(i):
        return int(poly[i]) if 0 <= i <= poly.degree() else 0

    return fmpz_mat(
        [
            [at(i - j) + (at(i - d + j) if 2 * j < d else 0) for j in range(d // 2 + 1)]
            for i in range(n // 2 + 1)
        ]
    )


@lru_cache(maxsize=1)
def windows():
    # Trial divisor from the absent modes. Verified independently by the
    # permutation recurrence and rank certificate, without numerical factorization.
    h = [
        4294967296,
        15032385536,
        23072866304,
        19285147648,
        12616269824,
        13304025088,
        9331269632,
        -11365121024,
        -25872800512,
        -13922679040,
        1259133376,
        -4620339564,
        -7541412528,
        15122656203,
        32730496866,
    ]
    rejected = fmpz_poly(h + h[-2::-1])
    odd, full = s.filters()
    separate = full // rejected
    assert full == separate * rejected
    mean = separate // separate.gcd(odd)
    assert separate.degree() == 212 and min(separate) > 0 and mean.degree() == 106
    # Prove that none of degree <=118 is nonnegative and nonzero.
    mat = shifted(mean, 118)
    a = mat.tolist()
    target = [17, 18, 30, 33, 46, 47, 49]
    y = fmpq_mat([[fmpq(1, max(map(abs, r)))] for r in a])
    delta = fmpq_mat([a[i] for i in target]).transpose().solve(-mat.transpose() * y)
    for j, i in enumerate(target):
        y[i, 0] += delta[j, 0]
    assert min(y.entries()) > 0 and not any((mat.transpose() * y).entries())
    # Construct strictly positive weights at degree 119.
    a = shifted(mean, 119).tolist()
    block = fmpz_mat([a[i] for i in [18, 33, 41, 42, 44, 47, 49]])
    b = fmpz_mat([[max(map(abs, r))] for r in block.tolist()])
    x = block.solve(b)
    den = abs(block.det())
    c = [int(v * den) for v in x.entries()]
    positive = mean * fmpz_poly(c + c[::-1])
    assert positive.degree() == 119 and min(positive) > 0
    return separate, mean, positive // positive.content()


GROUP = list(permutations(range(6)))
LOC = {p: i for i, p in enumerate(GROUP)}
SWAP = [tuple(i + (i == j) - (i == j + 1) for i in range(6)) for j in range(5)]
LEFT = [[LOC[tuple(y[x[k]] for k in range(6))] for x in GROUP] for y in SWAP]
RIGHT = [[LOC[tuple(x[y[k]] for k in range(6))] for x in GROUP] for y in SWAP]


def twice(q, j):
    # Gaussian-integer coefficients of 2 T† q T.
    h = q + q[:, LEFT[j]][:, RIGHT[j]]
    k = q[:, RIGHT[j]] - q[:, LEFT[j]]
    return h + np.stack([-k[1], k[0]])


def cycle(q):
    for j in (4, 2, 0, 3, 1):
        q = twice(q, j)
    return q


def probes():
    def p(j):
        a = np.zeros((2, len(GROUP)), dtype=object)
        a[0, 0] = 1
        a[0, LOC[SWAP[j]]] = -1
        return a

    left = p(1) + twice(p(2), 1)
    right = p(3) + twice(p(2), 3)
    mid = twice(twice(p(2), 1), 3)
    return np.stack(
        [
            twice(p(0), 1) + twice(p(4), 3),
            p(1) + p(3),
            mid,
            left + right,
            left,
            p(1),
            twice(p(0), 1),
        ],
        axis=-1,
    )


OUT = Path(__file__).with_suffix(".json")


def report():
    return {
        name: dict(numerators=list(map(str, p)), denominator=str(p(1)))
        for name, p in zip(
            ("single", "pooled_signed", "pooled_positive"), windows(), strict=True
        )
    }


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
