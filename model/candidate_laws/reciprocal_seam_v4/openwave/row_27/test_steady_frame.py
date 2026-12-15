"""Single letters, repeated letters and contact angles on a steady Level 4 guide."""

from itertools import combinations

import sympy as s

from ..row_26 import spectrum_bound as spec

WORDS = list(combinations(range(6), 2))
ONE = s.eye(15)


def perm(f):
    return ONE[[WORDS.index(tuple(sorted(f(k) for k in x))) for x in WORDS], :]


def swap(i, j):
    return perm(lambda k: j if k == i else i if k == j else k)


def marker(j):
    return s.diag(*[int(j in x) for x in WORDS])


def mean(x, op):
    """Numerators, with the common denominator 62 suppressed."""
    return s.expand((x.H * op * x)[0])


T = [s.expand((ONE + s.I * swap(i, i + 1)) / (1 + s.I)) for i in range(5)]
A = s.expand(T[1] * T[3])
B = s.expand(T[0] * T[2] * T[4])
F = s.expand(B * A)
V = s.Matrix([1, -1, 0, 0, 0, -1 + s.I, -s.I, 0, 0, 2, -s.I, 0, -1 + s.I, -1, 1])
U = s.Matrix([0, 0, 1, 1, 0, -1, 0, 0, -1, 0, 0, -1, 1, 0, 0])
W = s.Matrix([[int(i in x) for x in WORDS] for i in range(6)])


def test_coincidence_and_end_readout_for_every_steady_input():
    # All shared phases across opposite reflections, including different shapes.
    words = {k: spec.word_traces(k, 64) for k in spec.SHAPES}
    blocks = {k: spec.specht_traces(k, words) for k in words}
    root = 2 * spec.D**2
    shared = []
    for i, (even, _) in blocks.items():
        for j, (_, odd) in blocks.items():
            if even[0, 0] and odd[0, 0]:
                poly = spec.difference_polynomial(even, odd)
                if poly.eval(root) == 0:
                    assert poly.diff().eval(root) != 0
                    shared.append((i, j))
    assert shared == [("42", "51")]
    assert spec.restriction("42") & spec.restriction("51") == {(4, 1)}
    # A nonzero endpoint intertwiner between these two sectors.
    cycle = s.zeros(15, 1)
    for edge, weight in [((0, 1), 1), ((0, 2), -1), ((1, 3), -1), ((2, 3), 1)]:
        cycle[WORDS.index(edge)] = weight
    assert W * cycle == s.zeros(6, 1)
    c = s.Matrix([0, 1, -1, 0, 0, 0])
    assert (cycle.T * marker(0) * W.T * c)[0] == 2
    # A common observable transported to each other site uses the same map.
    for v, u in ((V, U), (A * V, A * U)):
        assert [s.expand((v.H * marker(i) * u)[0]) for i in range(6)] == [
            (1 + s.I) * t for t in (0, 1, 1, -1, -1, 0)
        ]


def test_steady_arms_and_both_record_cuts():
    reflection = perm(lambda k: 5 - k)
    assert reflection * V == V and reflection * U == -U
    assert W * V == s.zeros(6, 1)
    assert U == W.T * s.Matrix([1, -1, -1, 1, 1, -1]) / 2
    assert mean(V, ONE) == 14 and mean(U, ONE) == 6
    for vector in V, U:
        assert s.expand(F * vector) == s.expand(-s.I * vector)
    for sign in [1, -1]:
        x = 2 * V + sign * U
        for y in x, s.expand(A * x):
            assert mean(y, ONE) == 62
            assert [mean(y, marker(i)) for i in range(6)] == [10, 22, 38, 30, 14, 10][
                ::sign
            ]


def transition(x, turn, site):
    p = marker(site)
    return tuple(mean(s.expand(turn * proj * x), ONE - proj) for proj in (ONE - p, p))


def test_history_and_calibrated_turn_on_each_live_pair():
    roles = [(1, 0, 2, 3), (1, 2, 0), (2, 3, 0, 1), (4, 3, 5), (4, 5, 3, 2)]
    for sign in [1, -1]:
        x = 2 * V + sign * U
        for edge, (i, j, *witness) in enumerate(roles):
            y = x if edge % 2 else s.expand(A * x)
            layer = A if edge % 2 else B
            z = swap(i, j)
            k = sum((swap(j, g) - swap(i, g) for g in witness), s.zeros(15)) / 4
            invariant = k * (ONE - z)
            frame = (marker(i) - marker(j)) * (ONE - z) / 2
            assert mean(y, (ONE - z) / 2) == [6, 20, 26, 20, 6][edge]
            assert mean(y, invariant) == (1 + s.I) * [0, -8, -8, -8, 0][edge]
            assert (
                mean(y, frame)
                == (1 + s.I) * [4 + 2 * sign, -8, 4 * sign, -8, 4 - 2 * sign][edge]
            )
            for op in invariant, frame:
                assert mean(s.expand(layer * y), op) == s.expand(-s.I * mean(y, op))
            unlike = mean(y, (marker(i) - marker(j)) ** 2)
            assert unlike == [24, 34, 36, 34, 16][::sign][edge]
            carry, loss = transition(y, layer, j)
            assert 2 * (carry + loss) == unlike
            if edge in (0, 4):
                assert (carry, loss) == (7 + (2 if edge == 0 else -2) * sign, 3)
            # Disjoint live partners commute with these two-site measurements.
            slow = (s.sqrt(3) * ONE + s.I * z) / 2
            alias = T[edge].H
            assert 4 * sum(transition(y, slow, j)) == unlike
            assert sum(transition(y, alias, j)) == unlike / 2
            assert mean(s.expand(alias * y), frame) == s.expand(s.I * mean(y, frame))
