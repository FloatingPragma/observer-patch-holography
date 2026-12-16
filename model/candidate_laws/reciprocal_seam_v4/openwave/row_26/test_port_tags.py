"""Check the first two transfer matrices and the unsynchronized decoder."""

import json
from fractions import Fraction as Q

import pytest
import sympy as sp

from . import port_tags as tags


def test_local_transfer_and_background():
    bank, scale, lap = tags.prior.d.field()[0]
    ports = bank[:, [0, 2]]
    first = scale * ports
    second = 2 * first - scale * lap * first / 3
    for i, j in [(0, 1), (1, 0)]:
        assert ports[:, i].dot(first[:, j]) == 0
        assert ports[:, i].dot(second[:, j]) == sp.Rational(1, 54)
    record = json.loads(tags.OUT.read_bytes())
    replay = tags.report()
    reference = json.loads(tags.prior.OUT.read_bytes())
    actual = replay.pop("mixes")
    for fresh, saved, index in zip(actual, record.pop("mixes"), [0, 2], strict=True):
        assert saved == pytest.approx(fresh, rel=0, abs=2e-13)
        assert saved["P8_at_two"] == pytest.approx(
            reference["runs"][0]["p_background_at_two"][index], rel=0, abs=2e-13
        )
    assert actual[0]["P8_at_two"] - actual[1]["P8_at_two"] > 0.00023
    assert replay == record
    assert record["ports"] == [[1549354375, 8], [1549354416, 8]]
    for wait, readings in enumerate(record["arrivals"]):
        assert readings == [[2, "1/54"], [3, "1/54"], [2 + wait, "1/54"]]


def test_clocks_and_controls():
    # Different origins and arbitrary relative launch time, half-integer flight.
    for send in (-1, Q(3, 8), 1):
        h = [11 + 5 * n for n in [0, 1, send + Q(5, 2)]]
        p = [-4 + 7 * n for n in [send, Q(5, 2), Q(7, 2)]]
        assert tags.decode(h, p) == (Q(7, 5), Q(25, 2))
    rec = json.loads(tags.OUT.read_bytes())
    for key, ratio, half in [
        ("prompt", "2/3", "6"),
        ("known_wait", "2/3", "6"),
        ("hidden_wait", "2/3", "15/2"),
        ("changed_P_clock", "7/10", "6"),
    ]:
        assert tags.decode(rec[key]["H"], rec[key]["P"]) == (Q(ratio), Q(half))
    with pytest.raises(ValueError):
        tags.decode([0, 0, 2], [0, 2, 3])
