"""Controls on the registration, private counts, interval arithmetic and late copy."""

from copy import deepcopy
from math import log, sqrt

import pytest
from flint import arb, ctx

from . import pair_age as clock
from . import pair_window


def test_late_clock_and_copy():
    rows = clock.samples()
    result = clock.check(rows)
    assert result["unique"] == {
        3: 352,
        6: 206,
        11: 352,
        20: 206,
        37: 352,
        61: 352,
        103: 352,
        257: 223,
    }
    assert result["max_options"] == {
        3: 1,
        6: 64,
        11: 1,
        20: 65,
        37: 1,
        61: 1,
        103: 1,
        257: 2,
    }
    assert result["copied_aliases"] == {"()": 206, "(1,)": 146}
    assert result["order_rejections"] == 352
    # Substituting a different receiver or an incorrect age must fail.
    for k, v in [(1, rows[1][1]), (2, rows[0][4]), (9, rows[0][10])]:
        changed = deepcopy(rows)
        changed[0][k] = v
        with pytest.raises(AssertionError):
            clock.check(changed)


def test_calibration_and_envelopes():
    for size, radius in clock.EPS.items():
        assert sqrt(log(2 * 352 * 11 / 0.001) / (2 * size)) + 1e-10 < float(radius)
    with ctx.workprec(120):
        for q in (1, 3, 4):
            g, d = arb.pi() / 4, arb(q * q) / 216
            r = (g * g + d * d).sqrt()
            # Test every age, including those without simulated stops.
            gold = [
                (g / r * (k * r).sin()) ** 2 * clock.S for k in range(clock.HORIZON + 1)
            ]
            for a in pair_window.samples():
                if abs(a[2] - a[3]) == q:
                    for k, ((lo, hi), value) in enumerate(
                        zip(clock.intervals(*a[4:6]), gold, strict=True)
                    ):
                        assert (lo == hi == 0 and k == 0) or (lo < value < hi)


def test_equal_price_loses_the_age():
    table = list(clock.intervals(clock.N // 2, clock.N))
    assert {3, 7, 11} <= set(clock.decode(table, clock.M // 2, clock.M))
    with pytest.raises(AssertionError):
        list(clock.intervals(0, 0))
