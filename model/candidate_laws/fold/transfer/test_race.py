"""Check the phase law against sharp branches and a finite discrete renewal sum."""

from cmath import exp
from fractions import Fraction as Q
from itertools import product
from math import log, sqrt
import json

from .. import play
from . import race
from .service import SIGNS, X, Y, Z, fixed
from .test_service import paths


def test_source_and_hand_from_the_general_comparison():
    for source in race.SOURCES:
        tips = (X, source)
        plan = play.register(tips, (fixed(Z, Z), fixed(Z, None)))
        weights = dict(paths(tips, plan))
        for s, b in product(SIGNS, repeat=2):
            assert weights[s, b] == (1 + s * b * source[2]) / 4

    for r, (c, t), direction, axis in product(
        (X, Y, Z), race.TURNS, (-1, 0, 1), range(3)
    ):
        u, v = (c, direction * t) if direction else (1, 0)
        x, y, z = r
        after = (u * x - v * y, v * x + u * y, z)
        choices = tuple((None, (u, -s * v, 0)) for s in SIGNS)
        tips = (r, X)
        plan = (fixed(Z, Z), ((0,), choices), fixed((X, Y, Z)[axis], None))
        weights = dict(paths(tips, play.register(tips, plan)))
        for s, h, k in product(SIGNS, repeat=3):
            correction = h if axis != 2 else 1
            assert weights.get((s, h, k), 0) == Q(1 + k * correction * after[axis], 8)


def test_uniform_insertion():
    # Exhaust a full draw, including all rejections followed by rank zero.
    for k in range(1, 34):
        width = (k - 1).bit_length()
        for index, bits in enumerate(product(SIGNS, repeat=width)):
            draws = iter(bits + (-1,) * width)
            assert race.first_position(k, lambda: next(draws)) == (
                index == 0 or index >= k
            )
            assert len(list(draws)) == width * int(index < k)


def prediction(p, turn, always=False):
    c, s = map(float, turn)
    z = complex(c, s)
    q = 1 - p
    if always:
        return p * q / ((1 - p * z) * (1 - q * z.conjugate()))
    return (p * q) ** (1 - c) * exp(1j * s * log(p / q))


def series(p, z, always):
    # Enumerate the first 384 possible lengths. Remaining mass below 3e-18.
    term = 1
    total = 0
    for k in range(1, 385):
        total += (1 - p) * term
        term *= p * (z if always else (k - 1 + z) / k)
    return total


def test_races_at_both_speeds():
    for p, turn, always in product((0.8, 0.9), race.TURNS, (False, True)):
        z = complex(*map(float, turn))
        reference = series(p, z, always) * series(1 - p, z.conjugate(), always)
        assert abs(reference - prediction(p, turn, always)) < 1e-13


def test_delivered_races():
    reports = json.loads(race.FILE.read_text())
    assert set(reports) == {"20", "80"}
    eps = sqrt(2 * log(4000) / race.N)
    for report in reports.values():
        assert len(report["counts"]) == 8
        for index, row in enumerate(report["counts"]):
            yes, pages, forward, pos, back, neg, control, changed = row
            assert 0 <= yes <= race.N
            assert forward >= pos >= 0 and back >= neg >= 0
            assert pages >= 4 * (forward + back) + 5 * race.N
            i, j, t = index // 4, index // 2 % 2, index % 2
            p = float((1 + race.SOURCES[i][2]) / 2)
            target = prediction(p, race.TURNS[j])
            value = 2 * yes / race.N - 1
            assert abs(value - (target.imag if t else target.real)) <= eps
            if t:
                assert value > eps
            if (j, t) == (0, 1):
                assert 0 < changed <= forward + back - pos - neg
                assert 0 <= control <= race.N
                other = prediction(p, race.TURNS[j], True).imag
                comp = 2 * control / race.N - 1
                assert abs(comp - other) <= eps
                assert abs(comp - target.imag) > eps
                assert abs(value - other) > eps
            else:
                assert control == changed == 0
