"""Check the transfer to the simultaneous source and flight terms on the declared domain."""

from itertools import combinations

import numpy as np
import pytest

from ..pair_guide import plan, source
from ..port_motion import ports, release
from . import occupied, tree


def test_all_short_words_including_double_occupations():
    for width in range(2, 9):
        t = tree.Tree(width, -3)
        for i, j in combinations(range(width), 2):
            for word in range(1 << width):
                a, b = word >> i & 1, word >> j & 1
                middle = sum(word >> k & 1 for k in range(i+1, j))
                z = np.exp(.37j)
                v, u = t.swap(word, i, j, z)
                expected = (-1)**(a*b+middle*(a ^ b))*z**(a-b)
                assert abs(u-expected) < 1e-12
                assert v == word ^ ((a ^ b) << i) ^ ((a ^ b) << j)
                w, undo = t.swap(v, i, j, z)
                assert w == word and abs(undo*u-1) < 1e-12


def test_every_spectator_in_the_flight():
    for q in (-3, 3):
        t = tree.Tree(72, q)
        # Each local middle command is a character of the right cut. Verify its
        # complete linear form by visiting each basis word of that cut.
        for i in range(72):
            assert t.leg(0, i) == 1
            right = [r for s, _, r in t.paths[i] if s == "B"]
            assert sum(right) == (1 << 72)-(1 << (i+1))
            for x, y in combinations(right, 2):
                assert x & y == 0
            for j in range(72):
                if i != j:
                    assert t.leg(1 << j, i) == (-1)**int(j > i)
        for i, j, _, u in occupied.edges(12, ports.links(q)):
            i, j = int(i), int(j)
            word = (1 << i) | (1 << j)
            v, z = t.swap(word, i, j, u)
            assert v == word and abs(z+1) < 1e-11
            # A stationary 24-stock B background with one near stock.
            background = ((1 << 24)-1) << 24
            trial = background | 1
            v, z = t.swap(trial, i, j, u)
            w, inverse = t.swap(v, i, j, u)
            assert trial == w and abs(z*inverse-1) < 1e-11
        with pytest.raises(ValueError):
            t.leg(1, 0)
        with pytest.raises(ValueError):
            t.transfer(3, 0, 1)


def test_all_source_columns_and_held_out_dynamics():
    ref = source.Pair()
    law = occupied.Launch()
    for side in range(2):
        for k, arm in enumerate(ref.arms[side]):
            assert np.linalg.norm(law.blocks[side][k]-arm.generator(0).toarray()) < 1e-12
            assert np.linalg.norm(law.rotations[side][k]-source.rotate(arm)) < 1e-12
            assert np.linalg.norm(law.modes[side][k]-ref.modes[side][k]) < 1e-12
        for settings in (None, ((-2, 1, 3), (-1, 0, 2))[side]):
            expected = release.generator(side, links=ports.links(3 if side else -3),
                                         settings=settings)
            direct = occupied.guide(side, settings=settings)
            assert np.linalg.norm(direct-expected) < 1e-12
            # A one-stock test cannot see the change of junction law.
            control = occupied.guide(side, repeated=True, settings=settings)
            assert np.linalg.norm(control-direct) < 1e-12
    control = occupied.Launch(repeated=True)
    for drop in plan.LOADS:
        expected = ref.generator(drop)
        actual = law.generator(drop)
        assert actual.shape == (625, 625)
        assert np.linalg.norm((actual-expected).toarray()) < 1e-11
        assert np.linalg.norm((actual-control.generator(drop)).toarray()) > 60
        blank, emitted = law.emit(drop)
        x, y = ref.launch(drop)
        assert np.linalg.norm(x-blank)+np.linalg.norm(y-emitted) < 1e-10
        changed = control.emit(drop)[1]
        assert np.linalg.norm(emitted)**2-np.linalg.norm(changed)**2 > .4
        for side in range(2):
            z, missed = law.receive(emitted, side)
            assert missed < 1e-20
            assert np.linalg.norm(z-release.launch(ref, drop, side)[1]) < 1e-10
            assert control.receive(changed, side)[1] > .11
