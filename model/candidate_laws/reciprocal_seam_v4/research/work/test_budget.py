"""The first strict budget, using positive energy and no credit on demand."""

from itertools import product

import pytest

from .budget import from_inward, matched, report
from .rule import repair, exchange


def test_provisioned_bridges():
    data = report()
    assert len(data["bridges"]) == 12
    assert [r["available"] for r in data["bridges"]] == [
        0,
        0,
        3,
        27,
        9,
        0,
        0,
        9,
        9,
        9,
        3,
        9,
    ]
    donors = data["identical_donors"]
    assert [r["opened"] for r in donors] == [False, False, False, True]
    assert [r["terminal_levels"] for r in donors] == [[0], [9], [18], [0, 27]]
    assert donors[3]["outgoing"] == [0, 0, 0]


def test_same_exterior_and_recovery():
    for f in range(-30, 31):
        r = matched(f)
        b = r["available"]
        assert b == max(0, 9 - 6 * f)
        assert r["opened"] and len(r["terminal_levels"]) == 2
        if not b:
            assert not r["donors"]
            continue
        # The donor and the target have identical required exterior fluxes.
        (before,) = r["donors"]
        assert (-3 - before, before) == (-f, f - 3)
        # Recharging the original donor requires the reserve back.
        for x in repair(0, 6, f, b):
            back = exchange(4, 5, f, x.reserve)
            assert back.admitted == (x.term.flux == f)
            if back.admitted:
                assert (back.term.flux, back.reserve) == (before, 0)


def test_inward_allocation_and_tightness():
    for a, b in product(range(-20, 21), repeat=2):
        outward = (a, b, -3 - a - b)
        budget = from_inward(outward)
        for x in outward:
            assert budget >= max(0, 9 + 6 * x)
            assert all(y.admitted for y in repair(6, 0, x, budget))
    b = from_inward((3, -3, -3))
    assert b == 27
    assert not repair(6, 0, 3, b - 1)[0].admitted
    with pytest.raises(ValueError):
        from_inward((2, -3, -1))
    with pytest.raises(ValueError):
        from_inward((3, -2, -2, -2))
