from fractions import Fraction as F
import json

import pytest

from . import shared_relays as s


def test_receipt():
    assert json.loads(s.OUT.read_bytes()) == s.read()


def test_registered_and_held_links():
    a, b = s.preparation(1), s.preparation(4)
    assert a["bridges"] == [True, True, False, False]
    assert b["bridges"] == [True] * 4
    assert a["priorities"] == [6, 25, 24, 27]
    assert b["priorities"] == [21, 24, 1, 2]
    assert b["positive"] == [288, 290, 291, 480, 481, 483]
    assert b["negative"] == [401, 494] and b["sum_squares"] == 85
    assert a["field"] == [1, 2, 0, 0] and b["field"] == [2, 3, 4, -1]


def test_order_matters():
    row = s.preparation(4)
    row["priorities"][0] = 25
    with pytest.raises(AssertionError):
        s.check_actions(row, 0, 5)


def test_stability():
    a = s.limits()
    upper = F(a["radius_upper_strict"])
    assert 5 * upper + 2 * F(a["drift_exceeds"]) == 6
    assert 5 * upper + 4 * F(a["stable_wait_exceeds"]) == 14
    assert 4 * upper + 3 * F(a["common_legs_wait_exceeds"]) == 11
    assert 5 * F(a["no_drift_radius_at_least"]) == 6


def test_common_case_attains_timing_bound():
    controls = json.loads(s.OUT.read_bytes())["controls"]
    sharp = controls["sharp_common"]
    assert sharp["drift"] == "0"
    for i, t in enumerate(sharp["triples"]):
        assert t["length"] == s.limits()["common_legs_radius_at_least"]
        assert t["mean_wait"] == "2"
        if i:
            assert F(sharp["triples"][i - 1]["incoming"][1]) + F(t["incoming"][0]) == 2
    old = controls["retimed"]
    assert F(old["drift"]) > F(s.limits()["drift_exceeds"])
    assert all(F(row["mean_wait"]) < 2 for row in old["triples"])


def test_outside_first_bin():
    with pytest.raises(AssertionError):
        s.schedule([F(5, 8)] * 4, [(F(-1, 2), F(0))] * 3)
