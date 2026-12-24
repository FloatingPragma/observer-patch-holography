"""Audit the cost of the controller relative to independent Janus services."""

from collections import Counter
from itertools import product

import pytest

from ..janus import law as janus, network
from . import law


def issue(p, settings, target=None):
    if target is not None:
        settings = law.orient(p, settings, [target] * 3)
    word = []
    for q, u in settings:
        x, y = janus.reports(p, q, u)
        word.append(janus.Page(x, q, y, x * y))
        p = network.pole(q, x * y)
    return tuple(word)


def signs(settings, bits):
    return [
        (network.pole(q, s), network.pole(u, t))
        for (q, u), s, t in zip(settings, bits[:3], bits[3:], strict=True)
    ]


def code(word):
    return law.products(word) + tuple(law.message(word, k) for k in range(3))


@pytest.mark.parametrize("seed", [17, 3758])
def test_conditioned_word(seed):
    # Hold the axes fixed. All 12 raw orientation bits are equiprobable.
    (a, left), (b, right) = janus.opening(2, seed)
    target = (1, 0, 1, 1, 0)
    emitted = Counter()
    free = Counter()
    for bits in product((1, -1), repeat=12):
        first = signs(left, bits[:6])
        second = signs(right, bits[6:])
        both = issue(a, first) + issue(b, second)
        free[both] += 1
        head = issue(a, first, -1)
        routed = law.outgoing(second, head, target[2:])
        actual = head + issue(b, routed, 1)
        emitted[actual] += 1
    assert len(free) == 4096 and set(free.values()) == {1}
    constraints = Counter(code(w) for w in free)
    assert len(constraints) == 32 and set(constraints.values()) == {128}
    assert emitted == Counter({w: 32 for w in free if code(w) == target})


def test_each_constraint_binds():
    labels = tuple(product(range(2), repeat=2))
    assert {tuple(law.route([group])) for group in product(labels, repeat=4)} == set(
        product(range(2), repeat=3)
    )
