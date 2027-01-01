"""Exact error bounds for two protocols over a common exterior decision tree."""

from fractions import Fraction as F
from itertools import product

Z, L, R, D, M, N = 0, 1, 2, 3, 4, 7
H2, H3 = "slow2", "slow3"
SHARP = (Z, L, R, M, N)

# Each certificate weights signed half-differences of A and B on source pairs.
# The final three integers are the target coefficient, branch bound, error cost.
SHARP_TEST = ({Z: 4, N: -1}, {M: 4, N: -1}, (9, 6, 10))
EXTENDED_TESTS = (
    ({Z: 2, H3: -1, H2: -5}, {M: 4, H2: -4}, (10, 5, 16)),
    ({Z: 3, H2: -6}, {M: 6, H2: -4}, (13, 7, 19)),
)


def certificate(rows, test):
    a, b, expected = test

    def column(weights, setting):
        return sum(n * rows[i][setting] for i, n in weights.items())

    target = column(a, Z) + column(b, M)
    # On a fixed path the decoder of a final binary product can copy it,
    # reverse it or be constant. Constants have zero half-difference.
    maximum = max(
        u * column(a, s) + v * column(b, s)
        for s, u, v in product(range(8), (-1, 0, 1), (-1, 0, 1))
    )
    cost = sum(abs(n) for weights in (a, b) for n in weights.values())
    assert (target, maximum, cost) == expected
    return target, maximum, cost


def error(rows, actions, counts, visibility):
    """Maximum signed-mean error on all tested poles of this selector."""
    assert len(actions) == len(counts) and min(counts) >= 0 and sum(counts) > 0
    weights = [F(n, sum(counts)) for n in counts]

    def discrepancy(row, pole, answer, target):
        measured = sum(
            weight * action[answer] * pole * row[action[0]]
            for action, weight in zip(actions, weights, strict=True)
        )
        return abs(measured - visibility * pole * row[target])

    return max(
        discrepancy(row, pole, answer, target)
        for row in rows.values()
        for pole in (-1, 1)
        for answer, target in ((1, Z), (2, M))
    )


def verify(rows, tests, actions, endpoints):
    bounds = [certificate(rows, test) for test in tests]
    for epsilon, visibility, counts in endpoints:
        assert error(rows, actions, counts, visibility) == epsilon
        assert 0 <= visibility <= 1
        assert all(t * visibility <= c + w * epsilon for t, c, w in bounds)

    # Each adjacent pair attains the same linear upper bound at both ends.
    # Mixing those two selectors then certifies the entire segment.
    assert len(endpoints) == len(bounds) + 1
    for j, (t, c, w) in enumerate(bounds):
        for eps, value, _ in endpoints[j : j + 2]:
            assert t * value == c + w * eps
        assert endpoints[j][0] < endpoints[j + 1][0]
    assert endpoints[0][0] == 0 and endpoints[-1][1] == 1


def check(rows):
    """Input rows are signed product means on the positive poles, settings 0–7."""
    panel = {key: tuple(map(F, rows[key])) for key in (*SHARP, H2, H3)}
    assert all(
        len(row) == 8 and all(abs(v) <= 1 for v in row) for row in panel.values()
    )
    verify(
        {i: panel[i] for i in SHARP},
        (SHARP_TEST,),
        ((Z, 1, -1), (M, -1, 1), (N, -1, -1)),
        ((F(0), F(2, 3), (1, 1, 1)), (F(3, 10), F(1), (2, 2, 1))),
    )
    verify(
        panel,
        EXTENDED_TESTS,
        ((Z, 1, -1), (D, -1, -1), (M, -1, 1), (M, 1, 1), (N, -1, -1)),
        (
            (F(0), F(1, 2), (1, 1, 1, 0, 1)),
            (F(5, 18), F(17, 18), (14, 0, 11, 1, 10)),
            (F(6, 19), F(1), (16, 0, 13, 1, 8)),
        ),
    )
    return True
