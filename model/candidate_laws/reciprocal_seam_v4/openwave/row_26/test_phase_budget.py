"""Exact extrema, adjacent-bin adversaries and independent weighted means."""

import json
from fractions import Fraction as F

from . import phase_budget as b


def test_minima_for_matching_bins():
    for top, total in ((True, 494), (False, 495)):
        assert b.width(266, 266, top) <= b.LIMIT < b.width(265, 265, top)
        assert b.split(total, top)[0] <= b.LIMIT < b.split(total - 1, top)[0]
        assert b.width(512, 128, top) <= b.LIMIT < b.split(15, top, True)[0]
        # Cross-check the worst cell by exhausting both extreme indices.
        n, m = b.split(total, top)[1:]
        y = F(995) if top else 994 + F(1, m)
        assert b.width(n, m, top) == 320 / (y - F(1, m)) - (320 - F(1, n)) / y


def test_independent_rulers():
    assert F(1, 995 * 202 - 1) <= b.LIMIT < F(1, 995 * 201 - 1)
    # Opposite end-link deficits pass even all pair ceilings.
    for k in [0, 198]:
        x = [250 * i - 7 * (i > k) for i in range(200)]
        for j in range(200):
            assert all(0 <= (j - i) * 250 - (x[j] - x[i]) < 50 for i in range(j))

    db = json.loads(b.OUT.with_name("wide_push.json").read_text(), parse_float=F)
    uniform = []
    for trial in db["trials"]:
        p, q = (trial["end"][key] for key in ("live", "blank"))
        delta, ctrl = b.shifts(trial)
        uniform.append(delta)
        assert ctrl == sum(
            (250 * i - 7 * (i > 0)) * p[i] - (250 * i - 7 * (i == 199)) * q[i]
            for i in range(200)
        ) / (995 * 50 - 7)
        assert ctrl < -2 * b.ERROR and F(7, 50) < F(1, 7)
    assert b.floor_at(8, max(uniform) - 2 * b.ERROR) > 0
    assert b.floor_at(32, min(uniform) - 2 * b.ERROR) > 0
    assert b.floor_at(31, min(uniform) - 2 * b.ERROR) < 0
    assert b.report() == json.loads(b.OUT.read_text())
