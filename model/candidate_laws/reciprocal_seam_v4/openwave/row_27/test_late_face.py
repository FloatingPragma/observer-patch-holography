"""One held flux channel rejects a common point-port flight calibration."""

from fractions import Fraction as F
import json
from math import asin, ceil, sin

import numpy as np

from . import triangle_echo as echo
from ..row_26 import cap_mix


def test_extra_channel():
    rec = json.loads(echo.OUT.read_bytes())
    assert rec["faces"] == [126, 127, 128]
    assert rec["sends"]["single"] == [0, 1, 0]
    arm = rec["by_weight"]["1"]
    # One visit in each direction via 41. Two out and three back via 40.
    short = F(rec["two_count_calibration"]["41"][1])
    legs = [[F(q) for q in row] for row in arm["legs"]]
    assert legs[1][:2] == [0, F(2, 27)] and legs[0] == [0, 0, F(1, 81)]
    late = F(arm["echo"]["single"][1][0])
    assert F(arm["echo"]["single"][0][0]) == 0
    assert short == F(1, 9) and late == legs[1][1] * legs[0][2] == F(2, 2187)
    err = 2e-6
    assert err < 5e-5 < min(short, late) - err

    src, g, r, _, _ = cap_mix.chart_data()
    assert src == rec["source"]
    u = g["axes"][:, :3].copy()
    u /= np.linalg.norm(u, axis=1, keepdims=True)

    # Independent angular distances from the three-mode chord lengths.
    def angle(i, j):
        return 2 * asin(np.linalg.norm(u[i] - u[j]) / 2)

    a, b, c = angle(127, 41), angle(127, 40), angle(126, 40)
    np.testing.assert_allclose([b, c], r[[127, 126]], atol=1e-11, rtol=0)
    np.testing.assert_allclose(
        [a, b, c], [0.22477701, 0.34040306, 0.49071689], atol=1e-8, rtol=0
    )
    assert b > a and c > a
    ratio = (b + c) / (2 * a)
    assert 1 < ratio < 1.849 and 4 - 2 * ratio > 0.302
    assert (sin(b / 2) + sin(c / 2)) / (2 * sin(a / 2)) < ratio
    assert b + c + 0.02 < 4 * (a - 0.01)
    # One way to evade the comparison by giving 126 a separate delay.
    scale = 4.42
    two_legs = [2 * angle(127, i) for i in (39, 41, 40)] + [b + angle(128, 40), b + c]
    assert [ceil(scale * z) for z in two_legs] == [2, 2, 4, 4, 4]
    assert ceil(scale * (b + c) + 0.34) == 5
