"""Exact checks for the unmarked, freshly drawn Return Vote ensemble."""

from fractions import Fraction as F
from itertools import product

import pytest

from .law import issue
from .projection import N, WORDS, check, transfer
from .screen import screens


@pytest.mark.parametrize(
    ("m", "normalizer", "h", "certified", "live", "same", "mean"),
    [
        (5, F(82, 81), F(1), F(41, 1296), F(41, 81), F(7, 41), F(14, 41)),
        (6, F(244, 243), F(11, 16), F(61, 3888), F(671, 1944), F(41, 244), F(41, 122)),
    ],
)
def test_closed_law(m, normalizer, h, certified, live, same, mean):
    assert check(m) == dict(
        normalizer=normalizer,
        non_tie=h,
        certified=certified,
        live=live,
        same=same,
        raw=F(1, 6),
        mean_dot=mean,
    )


def test_first_view_on_small_screen():
    """Two paired addresses at one vertex are an actual observer restriction."""
    _, desk = issue(next(screens()))
    selected = {k for k, (g, h) in desk.items() if 3 in (g, h) and k[0] == 6}
    assert selected == {(6, 0), (6, 3)}
    assert len([k for k in desk if k[0] == 6]) == 5
    # On these addresses the unguarded provisional comparison has mass 1/4
    # on paired results. Its same-pole probability given pairing is 1/6.
    a, b = transfer()
    assert N == 24 and sum(a[0]) == 5 * N and sum(b[0]) == 0
    assert F(a.sum(), 5 * 4 * N**2) == F(1, 4)
    assert F(a[a == 10].sum(), a.sum()) == F(1, 6) != F(7, 41)


@pytest.mark.parametrize("m", [5, 6])
def test_redrawing_questions_biases_accepted_port_lists(m):
    """Sum over signs directly, retaining both contacts at the closing seam."""
    a, b = transfer()

    def mass(questions):
        rational = radical = 0
        for signs in product((-1, 1), repeat=m):
            words = [WORDS.index(pair) for pair in zip(questions, signs, strict=True)]
            x, y = 1, 0
            for i, j in zip(words, words[1:] + words[:1], strict=True):
                x, y = x * a[i, j] + 5 * y * b[i, j], x * b[i, j] + y * a[i, j]
            rational += x
            radical += y
        assert radical == 0
        return rational

    # All overall scales cancel. Fixed questions on retry would give ratio one.
    assert F(mass([0] * m), mass([1] + [0] * (m - 1))) == F(5, 3)
