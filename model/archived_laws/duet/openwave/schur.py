"""Exact arithmetic for Duet's regular dodecahedral adjacent launch.

Independent of the archives and the code computing the sampled statistic.
"""

import json
from pathlib import Path
from itertools import combinations, product

from sympy import Matrix, Rational, expand, sqrt, zeros, exp


def audit():
    phi = (1 + sqrt(5)) / 2
    # Coordinates scaled by sqrt(3).
    vs = list(product([-1, 1], repeat=3))
    for y, z in product([-1, 1], repeat=2):
        v = (0, y * phi, z * (phi - 1))
        for k in range(3):
            vs.append(v[k:] + v[:k])

    def dot(i, j):
        return expand(sum(x * y for x, y in zip(vs[i], vs[j], strict=True)))

    nb = [[j for j in range(20) if i != j and dot(i, j) == sqrt(5)] for i in range(20)]
    assert all(dot(i, i) == 3 and len(nb[i]) == 3 for i in range(20))
    pairs = sorted(combinations(range(20), 2), key=lambda p: p[1] in nb[p[0]])
    ix = {p: i for i, p in enumerate(pairs)}
    J = zeros(190, 190)
    T = zeros(190, 20)
    L = zeros(20, 20)
    for i in range(20):
        L[i, i] = len(nb[i])
        for j in nb[i]:
            L[i, j] = -1
    for i, (a, b) in enumerate(pairs):
        T[i, a] = T[i, b] = 1
        for x, y in [(a, b), (b, a)]:
            for z in nb[x]:
                if y == z:
                    continue
                J[i, i] += 1
                J[i, ix[tuple(sorted((y, z)))]] -= 1
    assert J == J.T and J * T == T * L
    assert J.diagonal().tolist()[0] == [6] * 160 + [4] * 30
    assert all(
        expand(x) == 0 for x in (L - (3 - sqrt(5)) * Matrix.eye(20)) * Matrix(vs)
    )
    A = T[160:, :]
    C = J[160:, 160:] - J[160:, :160] * J[:160, :160].inv(method="DM") * J[:160, 160:]
    assert C == C.T and C * Matrix.ones(30, 1) == Matrix.zeros(30, 1)
    # Modular rank can certify the characteristic-zero lower bound cheaply.
    from sympy.polys.matrices import DomainMatrix
    from sympy import GF

    def rank_lower(m):
        _, num = DomainMatrix.from_Matrix(m).clear_denoms(convert=True)
        return num.convert_to(GF(1009)).rank()

    assert rank_lower(A) == 20 and rank_lower(C) == 29 and rank_lower(C * A) == 19
    axis = A * Matrix(vs)
    sigma = (15831 - 1977 * sqrt(5)) / 6119
    assert all(expand(x) == 0 for x in (C - sigma * Matrix.eye(30)) * axis)
    r = phi / sqrt(3)
    assert (r - Rational(935, 1000)).is_negative and (
        sigma - Rational(1864, 1000)
    ).is_positive
    assert 2 * Rational(935, 1000) / (2 + Rational(1864, 1000)) < Rational(484, 1000)
    z = exp(-Rational(1, 32))
    return dict(
        sigma=str(sigma),
        rank=19,
        dipole=str((2 * z * r / (sigma + 2 * z)).evalf(16)),
        dipole_unit_closing=str((2 * r / (sigma + 2)).evalf(16)),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = audit()
    receipt = Path(__file__).with_suffix(".json")
    if receipt.exists():
        assert json.loads(receipt.read_text()) == result
    print(json.dumps(result, indent=2))
