"""Generate bearings from known trajectories, then discard the geometry."""

from fractions import Fraction as F
from math import exp, isclose, log
import json
import pytest
from . import read as m


def test_replay():
    got = m.record()
    assert json.loads(json.dumps(got, default=str)) == json.loads(
        (m.HERE / "record.json").read_bytes()
    )
    assert got["predicted"][1] < F(24, 100) < F(38, 100) < got["second"][0]
    with pytest.raises(ValueError):
        m.forecast(got["moment"][:5])


def trajectory(times):
    # Positions (x, sqrt(3)/10) on x = emission time - 1/2.
    for t in times:
        v = t - F(1, 2)
        x = (v * v - F(3, 100)) / (2 * v)
        assert x + F(1, 2) > 0 and (v - x) ** 2 == x * x + F(3, 100)
        yield x, F(1, 10)


def test_curved():
    times = [F(2**i) for i in (0, 2, 3, 4, 5)]
    m0 = list(trajectory(times))
    p = m.forecast(m0[:4])
    assert isclose(p["conditional_H_per_report"], log(2) / 2)
    assert isclose(exp(p["conditional_H_per_report"] * 2), 2)
    assert isclose(p["predicted_second_ratio"], 2 / 9)
    assert m.ratio(m0[1:])[0] <= F(2, 9) <= m.ratio(m0[1:])[1]


def test_flat():
    m0 = list(trajectory([F(i) for i in (1, 3, 4, 5, 6)]))
    assert m.ratio(m0[:4])[0] <= F(1, 3) <= m.ratio(m0[:4])[1]
    assert m.ratio(m0[1:])[0] <= F(1, 4) <= m.ratio(m0[1:])[1]
