"""Cross-check reciprocal timing with exact offsets and independent sign profiles."""
from fractions import Fraction
from itertools import permutations
import json
from math import log

import numpy as np
import pytest

from . import charged_flight as cf, clock, launch_radius, relay_hand, relay_period as rp, round_trip


def offset_test(dates, d, z, sign):
    """Propagate the lower endpoint ratios over paths of at most three hops."""
    a = [z**(sign*2*t) for t in dates]
    pairs = list(permutations(range(4), 2))
    bounds = {}
    for i, j in pairs:
        low, high = sorted(z**(sign*k) for k in (2*d[i][j]-1, 2*d[i][j]+1))
        bounds[i, j] = (a[i]+a[j]*low)/(a[j]+a[i]*high)
    u = [Fraction(1)]*4
    for _ in range(3):
        last = u.copy()
        for i, j in pairs:
            u[j] = max(u[j], last[i]*bounds[i, j])
    if any(u[j] < u[i]*bounds[i, j] for i, j in pairs):
        return False

    # Compare attainable distance intervals directly in the two directions.
    intervals = {}
    for i, j in pairs:
        intervals[i, j] = sorted(
            sign*a[i]*(u[i]-u[j]*z**(sign*k)) for k in (2*d[i][j]-1, 2*d[i][j]+1))
    for i, j in pairs:
        a0, a1 = intervals[i, j]
        b0, b1 = intervals[j, i]
        assert max(0, a0, b0) <= min(a1, b1) and min(a1, b1) > 0
    return True


def test_reciprocity():
    known = json.loads((clock.HERE/"relay_range.json").read_bytes())["histories"]
    sample = rp.report()
    assert sample["histories"].keys() == known.keys()
    for key, row in sample["histories"].items():
        t, d = row["dates"], row["lags"]
        assert t == known[key]["epochs"]
        assert d == known[key]["lags"]
        for name, sign in (("expansion", 1), ("contraction", -1)):
            limit = row[name]
            lo, hi = map(Fraction, limit["z"])
            assert hi-lo == Fraction(1, 2**42)
            assert offset_test(t, d, hi, sign)
            assert not offset_test(t, d, lo, sign)
            assert not offset_test(t, d, Fraction(1, 2), sign)
            low, high = limit["millionths"]
            assert low < -2.e6*log(float(hi)) < -2.e6*log(float(lo)) < high
            assert high-low == 1
    assert min(v["expansion"]["millionths"][1] for v in sample["histories"].values()) == 79753
    assert min(v["contraction"]["millionths"][1] for v in sample["histories"].values()) == 127211
    for row in sample["scores"].values():
        assert row["count"] == 103 and row["relay_count"] == 93
        assert row["relays"] > 8.9 and row["total"] > 9.4


def test_hand_coverage():
    for key in cf.bookings():
        if key.startswith("L1"):
            continue
        limits, (data, origin) = rp.panel(key)
        info, tape, signs = cf.delivery(key)
        _, prep = round_trip.prepare(info, tape["lo"]-tape["hi"])
        homes, paths = relay_hand.signs(info, tape, signs, prep)
        assert np.array_equal(homes, limits["homes"])
        for h, rows in zip(homes, paths, strict=True):
            np.testing.assert_array_equal(rows, data[origin == h])
        count = 512
        lo, hi = rp.return_redshift.envelope(data, count)
        for label in ("expansion", "contraction"):
            cap = .175*limits[label]["millionths"][1]/1.e6
            idx = int(count*cap/(3.14/6))
            upper = np.where(data["plus"], hi[:, idx], 1-lo[:, idx])
            for theta in np.linspace(0., cap, 27):
                p, _ = launch_radius.chance(data, theta)
                assert np.all(p <= upper)


def test_one_sided_wait():
    known = json.loads((clock.HERE/"relay_range.json").read_bytes())["histories"]["L2-7093"]
    t, d = known["epochs"], known["lags"]
    for sign, wait, expected in ((1, 93, [27, 27, -40]), (-1, 53, [67, -13, -40])):
        pieces = []
        for i, j in ((1, 2), (2, 3), (3, 1)):
            endpoints = (20*d[i][j], 20*d[i][j]-wait)
            n = max(min(20*t[i]*sign, (20*t[j]+u)*sign) for u in endpoints)
            m = min(min(20*t[j]*sign, (20*t[i]+u)*sign) for u in endpoints)
            pieces.append(m-n)
        assert pieces == expected
        assert sum(pieces)*2.99 > 60*log(2)


def test_offset_control():
    with pytest.raises(ArithmeticError):
        rp.isolate([1, 2, 1])
    with pytest.raises(ValueError):
        rp.certificate([0, 1, 2], [], 1)
    assert rp.variations([1, -3, 2]) == [1, -1]
    lo, hi = rp.isolate([1, -3, 2])
    assert lo < Fraction(1, 2) == hi
