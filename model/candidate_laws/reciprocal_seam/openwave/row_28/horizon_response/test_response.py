"""Check the loss reading, a calibrated synthetic exterior and the held-out station."""

from fractions import Fraction as Q
import json
from math import log

import pytest

from . import read as r


def test_receipt():
    data = r.read()
    assert json.loads((r.HERE / "record.json").read_bytes()) == data
    for row in data["readings"]:
        x = Q(row["x"])
        assert row["signal"]["first_electric_mean"] == "5/18"
        assert row["reverse"]["first_electric_mean"] == "1/6"
        assert row["blank"]["first_electric_mean"] == "2/9"
        assert row["common_exposure"]["fractional_squared_hand"] == "3/4"
        assert Q(row["common_exposure"]["pulse"]) == (2 + x) / 4
        for arm in ("signal", "reverse"):
            w = Q(row[arm]["pulse"])
            h0, h1 = row[arm]["hands_quiet_then_live"]
            # Each pure branch has conditional Z = (x ± t)/(1 ± xt).
            t = (2 * w - 1) / x
            for h, k in ((h0, -t), (h1, t)):
                z = (x + k) / (1 + k * x)
                assert abs(h**2 - (1 - z**2)) < 2e-10
    assert data["held_out_check"]["discrepancy"] == "49/225"


def test_positive_exterior():
    # A known change of area in quarter-area units.
    y = Q(9, 10)
    m = Q(171, 2000)
    s = 1000
    d = 190
    rates = []
    for x in r.STATIONS:
        f = 1 - x**2 - 2 * m / x
        assert f > 0
        rates.append(Q(3, 2) * f / (1 - x**2))
    a, b, c = r.STATIONS
    assert rates[0] == rates[2]
    assert r.infer_mass(a, b, *rates[:2]) == (m, Q(3, 2))
    lo, hi = r.horizon(m)
    assert lo <= y <= hi and d / (1 - lo**2) <= s <= d / (1 - hi**2)
    with pytest.raises(ValueError):
        r.infer_mass(a, c, rates[0], rates[2])
    with pytest.raises(ValueError):
        r.infer_mass(a, b, rates[1], rates[0])
    assert r.infer_mass(a, b, Q(3, 4), Q(3, 4)) == (0, Q(3, 4))


def test_incompatible_third_station():
    a, b, c = r.STATIONS
    assert r.coefficient(a) == r.coefficient(c)
    fa, fb, fc = [1 - (r.BIAS / x) ** 2 for x in r.STATIONS]
    with pytest.raises(ValueError):
        r.infer_mass(b, c, fb, fc)
    m, gain = r.infer_mass(a, b, fa, fb)
    assert m == Q(195, 1661)
    assert gain * (1 - 2 * r.coefficient(c) * m) == fa
    assert fc - fa > Q(1, 5)
    lo, hi = r.horizon(m)
    loss_lo, loss_hi = r.loss(r.BIAS)
    entropy = log(2) + 5 / 8 * log(5 / 8) + 3 / 8 * log(3 / 8)
    assert abs(entropy - loss_lo) < 1e-15
    assert (
        Q(11446, 10**5)
        < loss_lo / (1 - lo**2)
        < loss_hi / (1 - hi**2)
        < Q(11447, 10**5)
    )
