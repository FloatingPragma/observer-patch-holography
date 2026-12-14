"""An independent 200-dimensional calculation for the fixed-load comparison."""

from itertools import combinations
from math import pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import compare, meter, reservoir
from .arms import Arms


def independent(line, field, divisor):
    # Reconstruct each half separately as a two-particle or three-particle
    # exterior power. Constants common to all arms drop out of the probabilities.
    def half(number, start, end):
        parity = (-1.)**(number + np.arange(5))
        h = np.diag(parity/72) - pi/4*(np.eye(5, k=1) + np.eye(5, k=-1))
        e, u = np.linalg.eigh(h)
        words = list(combinations(range(5), number))
        overlap = np.array([[np.linalg.det(u[np.ix_(x, y)]) for y in words] for x in words])
        prices = np.array([sum(e[list(y)]) for y in words])
        hop = np.zeros((10, 10))
        for j, word in enumerate(words):
            if start in word and end not in word:
                after = tuple(sorted((set(word)-{start}) | {end}))
                hop[words.index(after), j] = 1
        return words, prices, overlap.T @ hop @ overlap

    wa, ea, a = half(2, 3, 4)
    wb, eb, b = half(3, 0, 1)
    product = np.add.outer(ea, eb).ravel()
    move = np.kron(a, b)
    zero = (0, 1)
    hole = (line-1,)
    new = (line-1, line+2)
    left = 10*wa.index(new) + wb.index((0, 1, 2))
    right = 10*wa.index(zero) + wb.index(tuple(sorted((*new, 2))))
    target = 10*wa.index(hole + (2,)) + wb.index((0, 1, line+2))
    # Fix eigenvector signs by constructive interference at the target.
    row = move[target, [left, right]]
    weight = np.hypot(*row)
    expected = pi/4*np.sqrt(line*2-1)
    assert abs(weight - np.sqrt(2)/12*expected/np.hypot(expected, 1/72)) < 1e-12
    block = pi/(4*divisor)*move
    h = np.block([[np.diag(product+(field+3)**2/108), block],
                  [block.T, np.diag(product+field**2/108)]])
    outgoing = expm(-1j*round(12*np.sqrt(2)*divisor)*h)
    return abs(outgoing[target, [left+100, right+100]] @ row/weight)**2


@pytest.mark.parametrize("line", (1, 2))
def test_no_central_transfer(line):
    s = Arms()
    angles = meter.angles(meter.infer(compare.moving(s)))
    h = reservoir.comparison(s, -2, 64, fixed=True)
    count = np.tile(s.cursor[:, 4], 2)
    assert np.all(h*(count[:, None]-count[None, :]) == 0)
    # Reflection followed by complement interchanges the two launches.
    reflect = np.array([s.lookup[tuple(np.flatnonzero(1-w[::-1]))] for w in s.filled])
    both = np.r_[reflect, reflect+len(reflect)]
    np.testing.assert_allclose(h[both][:, both], h, rtol=0, atol=1e-13)
    left, right, goal = reservoir.channels(s, angles, line)
    np.testing.assert_allclose(left[reflect], right, atol=1e-13)
    np.testing.assert_allclose(goal[reflect], goal, atol=1e-13)
    assert abs(np.vdot(left, right)) < 1e-12

    def trial(f, **kw):
        raw = reservoir.balanced(s, angles, f, 64, line, **kw)
        assert abs(raw["guide_gain"] - raw["store_paid"] - raw["switch"]) < 1e-10
        return raw

    plus, minus = trial(-2), trial(-2, sign=-1)
    assert plus["count"] == 1086
    assert plus["joint"] > .997 and minus["joint"] < 1e-20
    assert abs(plus["switch"]) < .000052
    assert .498 < (plus["joint"] + minus["joint"])/2 < .5
    assert abs(trial(-2, reverse=True)["joint"] - plus["joint"]) < 1e-10
    for field in (-3, -2, -1, 0):
        measured = trial(field)["joint"]
        if field != -2:
            assert measured < .0024
        assert abs(independent(line, field, 64)-measured) < 1e-10
        changed = reservoir.balanced(Arms(centre=field), angles, -2, 64, line)
        assert abs(changed["joint"]-plus["joint"]) < 1e-10


def test_one_transfer_meter_tracks_the_join():
    s = Arms()
    angles = meter.angles(meter.infer(compare.moving(s)))
    for f in (-3, -2, -1, 0):
        assert abs(reservoir.drop(reservoir.calibrate(f)) + (2*f+3)/36) < 1e-12
        raw = reservoir.pulse(s, angles, f, 64)
        assert abs(raw["guide_gain"] - raw["store_paid"] - raw["switch"]) < 1e-10
        if f == -2:
            assert raw["joint"] > .99988
        else:
            assert raw["joint"] < .021
        changed = reservoir.pulse(Arms(centre=f), angles, f, 64)
        assert changed["joint"] > .99988
