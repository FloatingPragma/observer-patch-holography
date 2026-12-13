"""Independently propagate the ten alternatives on the registered electric words."""

from itertools import product
import json
from math import pi
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from ...runner import check
from . import end_sign as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def native(g, d):
    _, links = m.staggered.wiring()
    s, locations, _ = m.staggered.book(links, -1)
    eye = np.eye(len(locations))
    field = np.diag((np.array(s.fluxes) ** 2).sum(1)) * (d / 3)
    u = eye
    for layer in s.layers:
        h = field + g * sum(eye - eye[s.swaps[j]] for j in layer)
        u = expm(-1j * h) @ u
    left = np.flatnonzero(locations == 0).item()
    twice = u @ u
    return abs(np.array([u[0, 0], twice[0, 0], twice[left, left]])) ** 2


def test_three_reports_and_reflection():
    check(m.read(), DATA)
    assert DATA["selected"] == 0 and DATA["sign"] == 1
    assert DATA["chi"][0] < 1 / 108 < DATA["chi"][1]
    # One actual witness. Simultaneous sign reversal cannot be resolved.
    fresh = native(pi / 4, 1 / 36)
    for row, p in zip(DATA["records"], fresh, strict=True):
        a, b = m.guide.bounds(row)
        assert a < p < b
    np.testing.assert_allclose(native(-pi / 4, -1 / 36), fresh, atol=1e-13, rtol=0)
    no = [m.guide.TRIALS // 2] * 2
    with pytest.raises(ValueError, match="unique signed branch"):
        m.infer(*DATA["records"][:2], no)


def test_every_branch_and_sign():
    assert len(DATA["aliases"]) == 5
    p = sum(DATA["crossing"]) / 2
    lo, hi = DATA["end_observed"]
    for i, branch in enumerate(DATA["aliases"]):
        g, d = m.a.invert(p, sum(branch["beta"]) / 2)
        for sign, name in ((-1, "negative"), (1, "positive")):
            rates = native(g, sign * d)
            for row, y in zip(DATA["records"][:2], rates[:2], strict=True):
                a, b = m.guide.bounds(row)
                assert a < y < b
            a, b = branch[name]
            assert a < rates[2] < b
            if (i, sign) != (0, 1):
                assert max(lo - b, a - hi) > 0.026
            # Change only the terminal bank and recover that sign and fold.
            n = round(float(rates[2]) * m.guide.TRIALS)
            row = [n, m.guide.TRIALS - n]
            ans = m.infer(*DATA["records"][:2], row)
            assert (ans["selected"], ans["sign"]) == (i, sign)
            for q, beta in product(DATA["crossing"], branch["beta"]):
                g1, d1 = m.a.invert(q, beta)
                assert a <= m.endpoint(q, g1, beta, d1, sign) <= b
