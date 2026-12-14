"""Independent volume brackets and finite balance certificates."""

from fractions import Fraction as F
import json
from math import comb

import numpy as np

from . import volume_control as c


def test_replay_and_calibration():
    data = json.loads(c.OUT.read_bytes())
    assert data == c.read()
    prompt = json.loads(c.live_prompt.OUT.read_bytes())
    assert (
        abs(
            prompt["reciprocal_sums_1e12"][0] / 1e12
            - data["reference_indicator"] / c.UNIT
        )
        < 1e-10
    )
    for trial in data["trials"][1:]:
        assert trial["triple_balance"] < trial["pair_balance"] < 0
    assert (
        data["trials"][-1]["prompt_area"] - data["trials"][-1]["area"] > 0.03 * c.UNIT
    )


def test_stationary_barrier():
    # W=1-z-3z²/7, L=W+zW'. W(L²+5z)-1 is strictly positive.
    b = F(3, 7)
    w = [1, -1, -b]
    lhs = [1, -2, -3 * b]
    sq = np.convolve(lhs, lhs)
    sq[1] += 5
    poly = np.convolve(w, sq)
    assert list(poly[:3]) == [1, 0, 0]
    end = F(154, 1000)
    for p in (w, lhs, list(poly[3:])):
        assert all(a < 0 for a in p[1:])
        assert sum(a * end**i for i, a in enumerate(p)) > 0
    low = F(147, 1000)
    assert 1 / (1 + end) - (1 - low - b * low**2) > F(22, 1000)


def test_independent_power_series():
    # For each rounded curvature and area, bracket the proper volume by
    # expanding (1-u)^(-1/2) with an exact geometric majorant.
    terms = [F(3 * comb(2 * n, n), 4**n * (2 * n + 3)) for n in range(90)]

    def bounds(w, k):
        u = k * w
        value = F(0)
        for a in reversed(terms):
            value = value * u + a
        return w**3 * value**2, w**3 * (value + u ** len(terms) / (1 - u)) ** 2

    for trial in json.loads(c.OUT.read_bytes())["trials"][1:]:
        r, k = trial["area"], trial["curvature"]
        assert bounds(F(r - 1, c.UNIT), F(k + 1, c.UNIT))[1] < 1
        assert bounds(F(r + 1, c.UNIT), F(k - 1, c.UNIT))[0] > 1
