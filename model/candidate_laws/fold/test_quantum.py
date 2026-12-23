"""Exact conditional sign predictions of Fold's single-seam client.

Use the ideal fresh contest mean on each branch. These tests concern the
installed continuation rule and do not estimate frequencies from seeds.
"""

from fractions import Fraction as Q
from itertools import product

import pytest

from . import play
from .law import X, Z, axes, dot, scale

SIGNS = (1, -1)
U = (Q(1, 3), Q(2, 3), Q(2, 3))
V = (Q(2, 3), Q(1, 3), Q(-2, 3))


def mean(table, question):
    return dot(play.vector(table, question), question[play.selected(question)[0]])


def fair(table, question, sign):
    assert mean(table, question) == 0
    return play.after(table, question, sign)


def half_turn(axis, v):
    return tuple(2 * dot(axis, v) * x - y for x, y in zip(axis, v, strict=True))


@pytest.mark.parametrize("p,q", [(Z, X), (X, Z), (U, V)])
def test_four_axis_transfer_against_reference(p, q):
    """Transfer A to B while D retains a complete set of comparisons with A."""
    assert dot(p, p) == dot(q, q) == 1 and dot(p, q) == 0
    for b, s, t in product(SIGNS, repeat=3):
        table = play.initial((X, scale(b, q), X))
        table = fair(table, (Z, None, Z), 1)
        table = fair(table, (p, p, None), s)
        table = fair(table, (q, None, None), t)

        # Expected BD table from the independently known AD correlations
        # diag(1, -1, 1), with the two reported half turns on B.
        expected = {(0, 0): 1}
        for k, axis in enumerate(axes, 1):
            column = scale(-1 if k == 2 else 1, axis)
            if t != b:
                column = half_turn(p, column)
            if s < 0:
                column = half_turn(q, column)
            expected[k, 0] = expected[0, k] = 0
            for j, value in enumerate(column, 1):
                expected[j, k] = value
        # A factors out as a reusable signed q pole, even on joint tests.
        assert table == {
            (i, j, k): a * value
            for i, a in enumerate((1, *scale(t, q)))
            for (j, k), value in expected.items()
        }


# The crossed programme uses four roles with a resettable helper B.
A, B, C, D = range(4)


def ask(axis, *roles):
    return tuple(axis if i in roles else None for i in range(4))


def correct(table, role, x, z):
    # A proper change of charts multiplies the Y sign by x*z.
    factors = (1, x, x * z, z)
    return {w: value * factors[w[role]] for w, value in table.items()}


def crossed(table, i, j, *, all_branches=True):
    """Compare all gate and helper reset signs in the same corrected chart."""
    assert mean(table, ask(X, B)) == 1
    live = {(): table}
    for question in (ask(Z, i, B), ask(X, B, j), ask(Z, B), ask(X, B)):
        live = {
            (*history, sign): fair(branch, question, sign)
            for history, branch in live.items()
            for sign in (SIGNS if all_branches else (1,))
        }
    canonical = live[1, 1, 1, 1]
    for (s, t, u, b), branch in live.items():
        branch = correct(branch, i, t, 1)
        branch = correct(branch, j, 1, s * u)
        assert correct(branch, B, b, 1) == canonical
    return canonical


def both_minus(table, i, j):
    """Chance of successive X_i and Z_j negatives after crossing."""
    out = crossed(table, i, j)
    p = Q(1 - mean(out, ask(X, i)), 2)
    if not p:
        return Q(0)
    negative = play.after(out, ask(X, i), -1)
    return p * Q(1 - mean(negative, ask(Z, j)), 2)


def check_aligned(table, i, j):
    for axis in axes:
        assert mean(table, ask(axis, i)) == mean(table, ask(axis, j)) == 0
    assert tuple(mean(table, ask(axis, i, j)) for axis in axes) == (1, -1, 1)
    for x, y in product(axes, repeat=2):
        if x != y:
            question = tuple(x if k == i else y if k == j else None for k in range(4))
            assert mean(table, question) == 0
    assert both_minus(table, i, j) == 0


def test_crossed_detector_on_balanced_poles():
    """The same detector distinguishes aligned Y from a reflected Y sign."""
    for axis in axes:
        rates = {}
        for parity in SIGNS:
            rates[parity] = (
                sum(
                    both_minus(
                        play.initial((scale(a, axis), X, scale(a * parity, axis), Z)),
                        A,
                        C,
                    )
                    for a in SIGNS
                )
                / 2
            )
        assert rates == {1: 0, -1: Q(1, 2)}
        assert (rates[1] + rates[-1]) / 2 == Q(1, 4)


@pytest.mark.parametrize("free", [A, C])
def test_crossed_y_sign_with_untouched_spectator(free):
    for pole in SIGNS:
        tips = (X, X, scale(pole, X), Z) if free == A else (scale(pole, Z), X, X, Z)
        before = crossed(play.initial(tips), free, D)
        after = crossed(before, A, C)
        for axis, sign in product(axes, SIGNS):
            query = ask(axis, D)
            early = crossed(fair(before, query, sign), A, C, all_branches=False)
            assert early == fair(after, query, sign)
        frame = (pole, 1) if free == A else (1, pole)
        check_aligned(correct(after, free, *frame), free, D)


def test_triad_sign_and_tilt():
    aligned = crossed(play.initial((X, X, Z, Z)), A, D)
    check_aligned(aligned, A, D)
    triad = crossed(aligned, A, C)
    assert triad[1, 0, 1, 1] == 1
    assert triad[2, 0, 2, 1] == triad[2, 0, 1, 2] == triad[1, 0, 2, 2] == -1
    for i, j, k in ((A, C, D), (A, D, C), (C, D, A)):
        for sign in SIGNS:
            conditional = fair(triad, ask(X, k), sign)
            check_aligned(correct(conditional, i, sign, 1), i, j)

    # Sum sign products from successive questions. A common positive YY
    # sign would instead predict an impossible tilt average of 171/125.
    for sign in SIGNS:
        d = (Q(3, 5), Q(4 * sign, 5), 0)
        total = 0
        for a, c in product(SIGNS, repeat=2):
            first = fair(triad, ask(d, A), a)
            second = fair(first, ask(d, C), c)
            total += a * c * mean(second, ask(d, D))
        assert Q(total, 4) == Q(-117, 125)
