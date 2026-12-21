"""An instrument claim must survive removal of every common time label."""

from fractions import Fraction
import numpy as np
import pytest
from ..unison import observer
from ..unison_loom.circuit_work.release import compare
from .audit import check_clocks, score_field
from .clock import predict, score
from .local import local
from .machine import Body, Store, SETTINGS, POS, NEG, ARRIVE, FLASH, longest
from .release import trial
from .traffic import hide, profile, invert, independent, survey


def test_retiling_uses_actual_inventory():
    bank = Store()
    packet = Body(3, bank)
    attempt = bank.issue(1)
    assert packet.hit(attempt) == (False, attempt)
    assert packet.beats == 0
    before = packet.a + packet.b
    supply = bank.issue(6)
    accepted, excess = packet.hit(supply)
    assert accepted and len(excess) == 2
    assert sorted(packet.a + packet.b + excess) == sorted(before + supply)
    assert [packet.cross() for _ in range(10)] == [False] * 9 + [True]
    spare = bank.issue(8)
    returned = packet.mirror(spare)
    assert len(returned) == 8 and not spare
    assert len(packet.area) == 1 and len(packet.area[0]) == 9


def test_integral_period_and_range():
    guess = predict((Fraction(9), Fraction(1)), Fraction(16))
    assert guess["cycles"] == 2
    assert guess["work"] == 4 and guess["period"] == 3
    with pytest.raises(ArithmeticError, match="integral"):
        predict((Fraction(10), Fraction(1)))
    with pytest.raises(ArithmeticError, match="mirror"):
        predict((Fraction(9), Fraction(1)), Fraction(15))
    assert predict((None, Fraction(1))) is None


def test_every_weak_profile_on_the_test_length():
    assert survey(23) == (4167, 19, 5)


def test_one_rest_is_ambiguous():
    a = profile(independent(4, 1, 2, 2, 1))
    b = profile(independent(7, 1, 1, 4, 1))
    assert a in (b, b[::-1])
    assert invert(a) is None


def test_rest_is_unique_even_when_two_trips_fit():
    f = profile(independent(12, 3, 1, 6, 2))
    assert invert(f) == (12, [(6, 2, 9, 6, 1), (6, 2, 12, 3, 1)])
    assert invert(f[::-1]) == invert(f)
    # Even loss of internal comparisons need not hide the rest length.
    g = profile(independent(12, 3, 1, 4, 7))
    assert invert(g)[0] == 8


def test_broken_comparisons():
    with pytest.raises(ArithmeticError, match="adjacency"):
        profile({40: (1, (10,)), 10: (1, (1,))})
    with pytest.raises(ArithmeticError, match="lost return"):
        profile({40: (1, (10,)), 10: (2, (40,))})
    with pytest.raises(ArithmeticError, match="line"):
        profile({3: (1, (4, 4))})
    assert invert((2, 2)) is None


@pytest.fixture(scope="module")
def released():
    return trial("spindle", 41193, 1, 1)


def test_both_displays_and_a_different_order(released):
    direct = trial("spindle", 41193, 1, 1, reverse=True)
    compare(direct, released, hands=True)
    answers = []
    for person in (0, 319):
        info, table, _, r = observer.delivered(
            *released, who=person, corner_bundle=True
        )
        assert "seed" not in info
        report = check_clocks(info, table)
        answers.append((report, r["active_sha256"]))
        assert report["status"] == "full"
        assert report["rest"] == 6 and report["release"] == [9, 1]
        assert report["carried"] == 12 and report["elapsed"] == 20
        assert report["length"] == 16 and report["work"] == 4
        expected, peak = local(info, SETTINGS[1], 38)
        assert peak > 1
        np.testing.assert_array_equal(
            expected, table["lab"][:, longest(info["neighbors"])]
        )
        assert score_field(info, table)["expected"] > 0
    assert answers[0] == answers[1]


def test_two_different_rest_costs_with_identical_field(released):
    other = trial("spindle", 41193, 2, 1)
    a = observer.delivered(*released, who=0, corner_bundle=True)
    b = observer.delivered(*other, who=319, corner_bundle=True)
    assert a[0] == b[0]
    for key in ("hi", "lo", "close", "rate"):
        np.testing.assert_array_equal(a[1][key], b[1][key])
    np.testing.assert_array_equal(a[2], b[2])
    assert a[-1]["active_sha256"] != b[-1]["active_sha256"]
    assert [invert(profile(hide(info, t["lab"])))[0] for info, t, *_ in (a, b)] == [
        6,
        8,
    ]


def test_strip_every_clock_and_counter(released):
    info, t, *_ = observer.delivered(*released, who=0, corner_bundle=True)
    x = t["lab"]
    empty = np.zeros_like(x)
    empty[:, :, [POS, NEG]] = x[::-1, :, [NEG, POS]]
    assert invert(profile(hide(info, empty)))[0] == 6
    assert score(info, empty)["status"] == "no opening"
    y = x.copy()
    y[:, :, FLASH + 6] = 0
    assert score(info, y)["status"] == "partial"
    y = x.copy()
    y[:, :, ARRIVE] *= 2
    with pytest.raises(ArithmeticError, match="carried"):
        score(info, y)
    with pytest.raises(ValueError, match="broken active"):
        observer.delivered(
            released[0], dict(t, lab=y), released[2], who=0, corner_bundle=True
        )
