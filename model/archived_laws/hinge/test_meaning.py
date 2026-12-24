from random import Random

import pytest

from . import meaning as m
from . import memory, law
from .screen import Screen
from .signed_service import PATCH, block


def test_every_rotation_and_mirror_control():
    s = Screen(0)
    actions = set(m.rotations())
    assert len(actions) == 60
    assert (
        sum(m.check_products(m.chart(s, [p[i] for i in PATCH])) for p in actions)
        == 1167360
    )
    bad = m.chart(s, PATCH)
    bad[0] = str.maketrans("IXYZ", "IYXZ")
    with pytest.raises(ValueError, match="sign"):
        m.check_products(bad)


@pytest.mark.parametrize("level", range(1, 6))
def test_marked_patch_and_ancestry_control(level):
    s = Screen(level)
    signs, _, q = law.settle(s, law.opening(s, 321))
    words = law.start(s, q)
    for _ in range(8):
        words = law.step(s, signs, words)
    cells = m.marked_patch(s)
    shifts = m.chart(s, cells)
    assert m.check_products(shifts) == 19456
    assert cells[4] // 4**level != 5
    with pytest.raises(ValueError, match="Missing"):
        m.chart(s, [i * 4**level for i in PATCH])
    # Independently issue the same checks in both marked frames.
    a, b = memory.blank(5), memory.blank(5)
    coin = Random(881)
    for cmd in block(3):
        if cmd.reset:
            a, b = memory.blank(5), memory.blank(5)
        x = cmd.query()
        y = m.transport(shifts, x)
        p = memory.chance(a, x)
        assert p == memory.chance(b, y)
        w = 1 if coin.randrange(p.denominator) < p.numerator else -1
        a, b = memory.check(a, x, w), memory.check(b, y, w)
        assert b == m.move_counts(shifts, a)


def test_every_descendant_segment_and_opposite_author():
    from itertools import product
    from .seam_refinement import segment

    levels = [Screen(i) for i in range(6)]
    for i, row in enumerate(levels[0].across):
        for j in row:
            hits = set()
            for path in product((0, 1), repeat=5):
                a, k, b, opposite = segment(levels, i, j, path)
                assert (b, opposite, a, k) == segment(
                    levels, j, i, [1 - t for t in path]
                )
                hits.add((a, k, b, opposite))
            assert len(hits) == 32


def test_whole_patch_refinement_on_one_preparation():
    from .seam_refinement import ask
    from .refinement import matched_opening, parent_reading
    from .signed_service import Service

    levels = [Screen(i) for i in range(3)]
    raw = law.opening(levels[0], 321)
    last = ()
    for depth, screen in enumerate(levels):
        if depth:
            raw = matched_opening(levels[depth - 1], screen, raw)
        signs, _, q = law.settle(screen, raw)
        first = law.step(screen, signs, law.start(screen, q))
        second = law.step(screen, signs, first)
        if depth:
            for i, old in enumerate(last):
                r = parent_reading(first[4 * i + 3], second[4 * i + 3])
                assert tuple(old) == r.settled
        last = signs
    program = list(block(3))
    actual = [t[3] for t in Service(program, 321).run() if t[2] < 4]
    coin = Random(321)
    ledger = memory.blank(5)
    coarse = memory.blank(5)
    for i, cmd in enumerate(program):
        if cmd.reset:
            ledger, coarse = memory.blank(5), memory.blank(5)
        reply, ledger = ask(levels, ledger, cmd, (i % 2, (i // 2) % 2), coin)
        assert reply == actual[i]
        coarse = memory.check(coarse, cmd.query(), actual[i])
        assert ledger == coarse
