from fractions import Fraction as F
import json
from math import exp, log
import pytest
from . import bell, memory, unseen
from .panel_readout import PANELS
from .screen import Screen


def test_two_cover_and_exhaustive_certificate():
    names = json.loads((bell.TAPE.parent / "reference_20.json").read_text())[
        "home_of_screen"
    ]
    s = Screen(0)
    links = {names[i]: {names[j] for j in row} for i, row in enumerate(s.across)}
    left, right = {0}, {1}
    for _ in range(3):
        left = left.union(*(links[h] for h in left))
        right = right.union(*(links[h] for h in right))
    assert len(left | right) == 18
    left = left.union(*(links[h] for h in left))
    right = right.union(*(links[h] for h in right))
    assert len(left) == len(right) == 19
    assert len(left | right) == 20 and set(PANELS[0]) <= left & right
    receipt = json.loads((bell.TAPE.parent / "unseen.json").read_text())
    assert len(unseen.programs()) == receipt["programs"] == 80
    assert receipt["classes"] == sum(receipt["witnesses"].values()) == 21264
    assert receipt["distinct_rates"] == 62
    assert receipt["numerical_rates"] == 59
    assert receipt["unconstrained_by_witness"]["blank"] == 80
    assert sum(receipt["unconstrained_by_witness"].values()) == 10248
    assert receipt["retained_fair"] == 32
    assert receipt["retained_fair_suffixes"] == [
        ["IXIII", "YIIII"], ["IXIII", "ZIIII"]
    ]
    assert min(map(F, receipt["min_gap"].values())) == F(1, 13)


def test_a_fair_sign_with_unequal_continuations():
    counts, _ = bell.prepare((1, 1, 1, -1, 1, 1))
    assert memory.chance(counts, "IX") == F(1, 2)
    after = [memory.check(counts, "IX", sign) for sign in (1, -1)]
    assert [memory.chance(state, "ZI") for state in after] == [1, F(9, 25)]

    def entropy(p):
        return -p * log(p) - (1 - p) * log(1 - p)

    cost = entropy(F(9, 25))
    best = 1 / (1 + exp(cost))
    assert 0.34221 < best < 0.34223
    assert entropy(best) + (1 - best) * cost > log(2) + cost / 2


def test_late_joint_price_without_probability_lookup(monkeypatch):
    counts, _ = bell.prepare((1,) * 6)
    counts = memory.check(counts, "YI", 1)
    q = "IY"
    price = memory.chance(counts, q)

    def forbidden(*args):
        raise AssertionError("The selector read the supplied probability")

    monkeypatch.setattr(memory, "chance", forbidden)
    plus, minus = (memory.check(counts, q, w) for w in (1, -1))
    observed, kind, monitor = unseen.choose(counts, q, plus, minus)
    assert price == observed and 0 < observed < 1 and observed != F(1, 2)
    assert monitor != q and kind in ("overlap", "disjoint")
    assert (
        memory.reading(plus, monitor) + memory.reading(minus, monitor)
    ) / 2 != memory.reading(counts, monitor)
    assert -sum(x * log(x) for x in (price, 1 - price)) < log(2)


def test_invisible_weak_pole_and_its_order_comparison():
    start = memory.blank(2)
    ready = memory.check(memory.check(start, "XI", 1), "IZ", 1)
    plus, minus = (memory.check(ready, "XZ", w) for w in (1, -1))
    assert all(
        memory.reading(plus, q) == memory.reading(minus, q)
        for q in set(plus) | set(minus)
    )
    with pytest.raises(ValueError, match="no separating"):
        unseen.choose(ready, "XZ", plus, minus)
    early = memory.check(start, "XZ", 1)
    one = memory.check(early, "XI", 1)
    odds = unseen.choose(
        one, "IZ", memory.check(one, "IZ", 1), memory.check(one, "IZ", -1)
    )[0]
    assert odds == F(9, 10) == memory.chance(ready, "XZ")


def test_entropy_rejects_hidden_reset_correlation():
    joint = [F(x, 8) for x in (3, 1, 1, 3)]
    assert sum(joint[:2]) == sum(joint[::2]) == F(1, 2)
    gap = sum(q * log(4 * q) for q in joint)
    assert gap > 0 and abs(2 * log(2) + sum(q * log(q) for q in joint) - gap) < 1e-14
