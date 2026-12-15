"""The V column in regional_scale, evaluated at both cuts before any twirl."""

from itertools import combinations

import sympy as sp


def test_steady_frame_v():
    # The two colour-2 positions in row_27/steady_frame.md order.
    pairs = list(combinations(range(6), 2))
    i = sp.I
    v = sp.Matrix([1, -1, 0, 0, 0, -1 + i, -i, 0, 0, 2, -i, 0, -1 + i, -1, 1])
    eye = sp.eye(15)

    def perm(f):
        indices = [pairs.index(tuple(sorted(map(f, pair)))) for pair in pairs]
        return eye[:, indices]

    def swap(a, b):
        return perm(lambda j: b if j == a else a if j == b else j)

    turn = [sp.expand((eye + i * swap(j, j + 1)) / (1 + i)) for j in range(5)]
    a = turn[1] * turn[3]
    b = turn[0] * turn[2] * turn[4]
    reverse = perm(lambda j: 5 - j)
    y = sp.expand(a * v)
    assert sp.expand(b * y) == sp.expand(-i * v)
    assert sp.expand(a * b * y) == sp.expand(-i * y)
    for before_a, x in ((True, v), (False, y)):
        assert reverse * x == x
        assert sp.expand((x.H * x)[0]) == 14
        for left, c, r in ((1, 2, 3), (4, 3, 2)):
            p, q, f = [
                (eye - swap(j, k)) / 2 for j, k in ((left, c), (c, r), (left, r))
            ]
            active, other = (p, q) if before_a else (q, p)
            u = eye - (1 + i) * active
            ordered = active + 2 * u.H * other * u
            total = p + q + f
            alt = total * (2 * total - 3 * eye) / 9
            numerators = [
                sp.expand((x.H * h * x)[0]) for h in (p, q, f, ordered - total, alt)
            ]
            assert numerators == [5, 6, 7, -6, 0]
            # Omitting the order change at the B origin reverses the sign.
            wrong = other + 2 * (eye - (1 - i) * other) * active * (
                eye - (1 + i) * other
            )
            assert sp.expand((x.H * (wrong - total) * x)[0]) == 6
