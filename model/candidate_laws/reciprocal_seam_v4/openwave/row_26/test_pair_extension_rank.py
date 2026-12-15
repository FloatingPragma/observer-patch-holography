"""Exact rank and transport certificates for pair_extension.md.

Columns are Hermitian with real coefficients. Test real and imaginary parts
of all marker matrix entries separately. Full-colour products are computed
in the permutation algebra, without diagonalizing a 729 by 729 matrix.
"""

from collections import Counter

import sympy as sp

IDENTITY = tuple(range(6))
ONE = {IDENTITY: 1}
# Coefficients of twice the measured score, then the homogeneous solution.
SCORE = (3, -1, -1, -1, 0, 1, 2, -2, 2, -2)
SIGN = (1, -1, -1, -1, 1, 0, 0, 0, 0, 0)


def swap(i, j):
    image = list(IDENTITY)
    image[i], image[j] = j, i
    return {tuple(image): 1}


def product(left, right):
    # p maps each input site to its output site. Gaussian integers only.
    out = Counter()
    for p, u in left.items():
        for q, v in right.items():
            out[tuple(p[i] for i in q)] += u * v
    return out


def combine(columns, weights):
    out = Counter()
    for c, w in zip(columns, weights, strict=True):
        for p, z in c.items():
            out[p] += w * z
    return out


def basis(first):
    cols = [Counter() for _ in range(6)]
    for centre in range(1, 5):
        active, idle = (
            (centre + 1, centre - 1)
            if centre % 2 == first
            else (centre - 1, centre + 1)
        )
        a, b = swap(centre, active), swap(centre, idle)
        for c, t in zip(cols[:4], (ONE, a, b, swap(active, idle)), strict=True):
            c.update(t)
        cycles = product(a, b), product(b, a)
        cols[4].update(combine(cycles, (1, 1)))
        cols[5].update(combine(cycles, (1j, -1j)))
    return cols + [ONE, swap(0, 1), ONE, swap(4, 5)]


def marker(op):
    entries = [0] * 36
    for p, z in op.items():
        for j, i in enumerate(p):
            entries[6 * i + j] += z
    return [int(v.real) for v in entries] + [int(v.imag) for v in entries]


def test_marker_kernel_both_origins():
    blank = sp.Matrix(
        [
            [1, 1, 1, 1, 2, 0, 0, 0, 0, 0],
            [0, 0, 0, 0, 0, 0, 1, 1, 0, 0],
            [0, 0, 0, 0, 0, 0, 0, 0, 1, 1],
        ]
    )
    for first in (1, 0):
        raw = sp.Matrix([marker(c) for c in basis(first)]).T
        matrix = blank.col_join(raw)
        assert matrix.rank() == 9 and matrix * sp.Matrix(SIGN) == sp.zeros(75, 1)
        # Directly reconstruct 2Q from the two marker permutations.
        eye = sp.eye(6)

        def gate(start):
            order = list(IDENTITY)
            for j in range(start, 5, 2):
                order[j], order[j + 1] = order[j + 1], order[j]
            return (1 - sp.I) * (eye + sp.I * eye.extract(order, IDENTITY)) / 2

        f = gate(1 - first) * gate(first)
        q = (4 * eye - 2 * (1 - sp.I) * f - 2 * (1 + sp.I) * f.H).expand()
        assert blank * sp.Matrix(SCORE) == sp.zeros(3, 1)
        assert raw * sp.Matrix(SCORE) == sp.Matrix(
            [sp.re(v) for v in q] + [sp.im(v) for v in q]
        )


def layer(first, sign):
    result = ONE
    for j in range(first, 5, 2):
        result = product(result, combine((ONE, swap(j, j + 1)), (1, sign * 1j)))
    return result


def transported(op, first):
    return product(layer(first, -1), product(op, layer(first, 1)))


def diagonal(op, word):
    value = sum(
        z for p, z in op.items() if all(word[i] == word[j] for i, j in enumerate(p))
    )
    assert value == int(value.real)
    return int(value.real)


def test_full_transport_and_two_witnesses():
    score = [combine(basis(i), SCORE) for i in (0, 1)]
    for first in (1, 0):
        # Each factor I+iS omits a normalization of modulus sqrt(2).
        left = transported(score[1 - first], first)
        assert left == Counter(
            {p: 2 ** (3 - first) * v for p, v in score[first].items()}
        )
    # The same sum of four unnormalized antisymmetrizers at either origin.
    sign = combine(basis(0), SIGN)
    assert sign == combine(basis(1), SIGN)
    after = transported(sign, 1)
    words = ("010020", "012000")
    assert sorted(words[0]) == sorted(words[1])
    assert tuple("".join(str(int(c) + 1) for c in w) for w in words) == (
        "121131",
        "123111",
    )
    # 24 times (projector sum before A, negative projector sum after A).
    witness = sp.Matrix([[4 * diagonal(sign, w), -diagonal(after, w)] for w in words])
    assert witness == sp.Matrix([[0, -4], [8, -8]]) and witness.det() == 32
