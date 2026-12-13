"""One temporary middle predicate, two full exchanges, one controlled collar turn."""

from collections import defaultdict
from functools import cache
from itertools import product
from typing import NamedTuple

import numpy as np

from ....reciprocal_seam.electric import CHARGE_THIRDS as Q, swap_term
from ..ties.study import tie


class Word(NamedTuple):
    left: int
    middle: int
    right: int
    f: int
    g: int

    def exterior(self):
        return (
            Q[self.left] - self.f,
            Q[self.middle] + self.f - self.g,
            Q[self.right] + self.g,
        )


def single(i):
    return int(1 <= i <= 5)


def exchange_mr(w):
    t = swap_term(w.middle, w.right, w.g)
    return Word(w.left, t.left, t.right, w.f, t.flux)


@cache
def collar(a, b, f):
    """The controlled call must restore *all* of the native write's work."""
    _, write, reverse, turn = tie(a, b, f)
    pulse = (np.eye(4) + 1j * reverse) / (1 + 1j)
    ideal = np.array([[1, 1j], [1j, 1]]) / (1 + 1j)
    assert np.array_equal(reverse @ write, write[:, ::-1])
    assert np.array_equal(pulse @ write, write @ ideal)
    assert np.max(abs(turn - ideal)) < 1e-14
    return tuple(ideal[:, 0])


def circuit(w):
    """All conditional alternatives are coherent. Only M owns the predicate."""
    bit = single(w.middle)
    staged = exchange_mr(w)
    terms = {staged: 1}
    if bit and (
        single(staged.left)
        and staged.middle == 0
        or single(staged.middle)
        and staged.left == 0
    ):
        a, b = collar(staged.left, staged.middle, staged.f)
        x = swap_term(staged.left, staged.middle, staged.f)
        terms = {staged: a, Word(x.left, x.right, staged.right, x.flux, staged.g): b}
    out = {}
    for intermediate, amp in terms.items():
        dest = exchange_mr(intermediate)
        assert (bit ^ single(dest.middle)) == 0 and dest.middle == w.middle
        assert (
            dest.exterior()
            == intermediate.exterior()
            == staged.exterior()
            == w.exterior()
        )
        out[dest] = amp
    return out


def direct(w):
    """Outer switch with matched fluxes, derived independently of the routing."""
    a, b, c, f, g = w
    if single(b) and (a == 0 and single(c) or c == 0 and single(a)):
        d = Q[c] - Q[a]
        return {w: (1 - 1j) / 2, Word(c, b, a, f + d, g + d): (1 + 1j) / 2}
    return {w: 1}


def twice(w):
    out = defaultdict(complex)
    for x, a in circuit(w).items():
        for y, b in circuit(x).items():
            out[y] += a * b
    return {y: amp for y, amp in out.items() if amp}


def transfer(w):
    (dest,) = twice(w).items()
    assert dest[1] == 1
    return dest[0]


def verify():
    counts = [0, 0]
    for a, b, c in product(range(7), repeat=3):
        for f, g in product(range(-3, 4), repeat=2):
            w = Word(a, b, c, f, g)
            out = circuit(w)
            assert out == direct(w)
            y = transfer(w)
            assert transfer(y) == w and y in out
            counts[int(w != y)] += 1
    return dict(fixed=counts[0], active=counts[1])
