from collections import Counter
from fractions import Fraction as F
from itertools import product
import json

import pytest

from . import evaluate as m


def test_coverage_copies_and_withheld_predictions():
    data = json.loads((m.HERE / "panel.json").read_text())
    verdict = json.loads((m.HERE / "verdict.json").read_text())
    assert m.inspect(data) == verdict["measurements"]
    assert m.controls() == verdict["controls"]
    for name in ["panel", "held"]:
        panel = data[name]
        with pytest.raises(ValueError):
            m.prepare(panel[:-1] + panel[0:1])
        with pytest.raises(ValueError):
            m.compare([x["step"] for x in panel][:-1])
        panel[0]["receiver_copy"][1] += 1
        with pytest.raises(ValueError):
            m.prepare(panel)


def test_nonuniform_and_unassigned_receivers():
    for upper, lower, a, b, c in product(range(-3, 4), repeat=5):
        steps = m.menu(upper, lower, [a, b, c])
        flags = m.compare(steps)
        assert flags["odd"] == (upper != lower)
        assert flags["opposite_pairs"] == sum(r > 0 and -r in steps for r in set(steps))
        if flags["certifies_whole"]:
            assert upper + lower != 0 and upper * lower == 0
    assert not m.compare(m.menu(0, 2, [1] * 3))["certifies_whole"]


def test_sign_relabel_and_orientation_ambiguity():
    steps = m.menu(0, -3, [1] * 3)
    assert m.compare(steps) == m.compare([F(-(s**3), 7) for s in reversed(steps)])
    assert Counter(steps) == Counter(m.menu(0, 3, [4] * 3))
    assert Counter(steps) == Counter(m.menu(-3, 0, [1] * 3))


def test_exact_resolution_and_pairing_are_essential():
    split = m.menu(F(-1, 10), F(-29, 10), [1] * 3)
    assert not m.compare(split)["certifies_whole"]
    assert m.compare([round(s) for s in split])["certifies_whole"]
    halves = m.menu(-1, -1, [1] * 3)
    assert not m.compare(halves)["certifies_whole"]
    # Dropping one matching reference and doubling another can mimic odd multiplicity.
    halves[0] = halves[1]
    assert m.compare(halves)["certifies_whole"]


def test_signed_inverse_exhaustive():
    from .inverse import alternatives, replay

    data = json.loads((m.HERE / "panel.json").read_text())
    a = replay(data)
    assert a["calibrated"] == [0, 1, 1, 1, 0, -3, -3]
    assert a["alternatives"] == [(-3, (1, 1, 1)), (3, (4, 4, 4))]
    assert a["held"] == dict(bookings=14, births=14)
    total = missed = 0
    for u, v, a, b, c in product(range(-3, 4), repeat=5):
        steps = m.menu(u, v, [a, b, c])
        if m.compare(steps)["certifies_whole"]:
            total += 1
            assert (u + v, tuple(sorted((a, b, c)))) in list(alternatives(steps))
        elif (u == 0) != (v == 0):
            missed += 1
    assert (total, missed) == (2432, 1684)


def test_nonidentifiability_and_corruption():
    from .inverse import infer

    with pytest.raises(ValueError, match="permutation"):
        infer(m.menu(0, -3, [1, 2, 4]), 3)
    with pytest.raises(ValueError, match="unresolved"):
        infer(m.menu(0, -3, [1, 1, 1]), 0)
    with pytest.raises(ValueError, match="missing translate"):
        infer(m.menu(0, -3, [1, 1, 1])[:-1] + [19], 3)


def test_independent_parent_disambiguates_nonadditive_menu():
    from .inverse import parent_only

    actual = m.menu(0, -3, [1] * 3)
    foil = m.menu(-1, -4, [-1, 0, 0], d=-4)
    assert Counter(actual) == Counter(foil)
    assert parent_only(actual, -3) == [(-3, 0)]
    assert parent_only(actual, 3) == [(0, 3)]
    assert (-4, -1) in parent_only(foil, -4)
    assert parent_only([F(x, -5) for x in actual], F(3, 5)) == [(0, F(3, 5))]
