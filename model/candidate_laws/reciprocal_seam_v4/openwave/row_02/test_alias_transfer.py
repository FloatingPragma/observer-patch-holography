"""Independent contact matrices, branch checks, and native seven-count forecasts."""

from itertools import product
import json
from math import acos, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from . import alias_transfer as a
from ...runner import check

SAVED = json.loads(Path(a.__file__).with_suffix(".json").read_bytes())


def contact(g, d):
    # Strip the mean local price. The upper-left argument is on [0,π/2).
    h = np.array([[-d / 2, -g], [-g, d / 2]])
    step = expm(-1j * h)
    return abs(step[0, 1]) ** 2, 2 * (d + np.angle(step[0, 0]))


def test_corners_and_native_schedule():
    check(a.read(), SAVED)
    chart, _, layers, _ = a.guide.guide_alias.setup()
    plan = [np.array(layer) for layer in layers]
    native = json.loads(Path(a.staggered.__file__).with_suffix(".json").read_bytes())
    for label, panel in SAVED["panels"].items():
        first, second = [
            x[0] / native["trials"] for x in native["panels"][label]["home"][:2]
        ]
        p = 1 - sqrt(first)
        v = 2 * p * (1 - p)
        b = acos((first**2 + v**2 - second) / (2 * first * v)) / 2
        aliases = (b, pi - b, pi + b, 2 * pi - b, 2 * pi + b)
        assert 3 * pi - b > a.limit(p) > aliases[-1]
        for j, (beta, opt) in enumerate(zip(aliases, panel["aliases"], strict=True)):
            assert opt["beta"][0] < beta < opt["beta"][1]
            for x, y in product(panel["crossing"], opt["beta"]):
                g, d = a.invert(x, y)
                assert opt["g"][0] < g < opt["g"][1]
                assert opt["D"][0] < d < opt["D"][1]
                np.testing.assert_allclose(contact(g, d), [x, y], rtol=0, atol=4e-14)
            # The alternatives agree at both training returns. Propagate
            # the two lowest candidates on the measured schedule directly.
            g, d = a.invert(p, beta)
            np.testing.assert_allclose(
                a.witness(g, d), [first, second], rtol=0, atol=2e-14
            )
            if j < 2:
                lo, hi = panel["predicted" if j == 0 else "next_alias_control"]
                for direction in (-1, 1):
                    (r,) = a.guide.returns(
                        plan,
                        len(chart["source_offsets"]),
                        a.guide.CENTRE,
                        direction * d,
                        (11,),
                        rate=g,
                    )
                    assert lo < r < hi
        low, high = panel["observed"]
        x, y = panel["predicted"]
        assert x < low < high < y
        assert len(panel["aliases"]) == 5 and panel["selected"] == 0
    left, right = SAVED["panels"].values()
    for i, j in product(range(5), repeat=2):
        x = left["aliases"][i]["g"]
        y = right["aliases"][j]["g"]
        if (i, j) != (0, 0):
            assert max(x[0], y[0]) - min(x[1], y[1]) > 0.004


def test_no_fixed_parameter_or_slope_ratio():
    # Different g. Choose neither an integer slope ratio nor the deposited slopes.
    exchange = 0.72
    rows = []
    for slope in (0.043, 0.104):
        p, angle = contact(exchange, slope)
        samples = []
        for n in (1, 2):
            # Independent integration of the staggered transfer on the circle.
            c, s = sqrt(1 - p), 1j * sqrt(p)
            first = np.array([[c, s], [s, c]])
            obs = []
            for z in np.exp(2j * pi * np.arange(11) / 11):
                second = np.array([[c, s / z], [s * z, c]])
                sweep = np.diag(np.exp(1j * angle * np.array([1, -1]))) @ second @ first
                obs.append(np.linalg.matrix_power(sweep, n)[0, 0])
            hits = round(abs(np.mean(obs)) ** 2 * a.guide.TRIALS)
            samples.append([hits, a.guide.TRIALS - hits])
        rows.append(samples)
    common, panels = a.fit(rows, 7)
    assert common[0] < exchange < common[1]
    for panel, slope in zip(panels, (0.043, 0.104), strict=True):
        lo, hi = panel["aliases"][panel["selected"]]["D"]
        assert lo < slope < hi
    with pytest.raises(ValueError, match="Common exchange"):
        a.fit([rows[0], rows[0]], 7)
    for p, b in ((0.0, 0.0), (1.0, 0.1), (0.5, -0.1), (0.5, a.limit(0.5))):
        with pytest.raises(ValueError, match="branch"):
            a.invert(p, b)
