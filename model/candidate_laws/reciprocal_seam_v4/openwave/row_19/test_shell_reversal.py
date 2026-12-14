"""Rational checks of the shell contrast and a positive extended control."""

from fractions import Fraction as Q
from itertools import product
import json

import numpy as np

from . import shell_reversal as s


def test_error_boxes():
    saved = json.loads(s.OUT.read_bytes())
    assert saved == s.run()
    rows = json.loads(s.m.OUT.read_bytes())["slopes_millionths"]
    assert saved["cap_sizes"] == [8, 12, 13]
    for study in saved["if_common_nonnegative_kernel"]:
        e = study["error_millionths"]
        k = 1 / Q(*study["maximum_radius_factor"])
        f = Q(*study["minimum_fractional_shell_reversal"])
        m = Q(*study["flat_total_factor_minimum"])
        growth = Q(rows[2][0] - e, rows[1][0] + e)
        assert 1 / k**4 < Q(101482, 100000) and growth > Q(157425, 100000)
        assert growth * k**4 > Q(155, 100)
        assert f > Q(725, 10000) and 1 / k < Q(100369, 100000) and m > 78
        if e == 110:
            assert f > Q(806, 10000) and 1 / k < Q(100101, 100000) and m > 286
        assert (rows[2][0] - e) * k >= (rows[1][0] + e) * (k * k + m * (1 - k * k))
        # Fractional linear bounds attain extrema at endpoints.
        for shifts in product((-e, e), repeat=6):
            y = np.array(rows, dtype=object)[:, 2:] + np.reshape(shifts, (3, 2)).astype(
                object
            )
            diff = y[:, 0] - y[:, 1]
            avg = (y[:, 0] + y[:, 1]) / Q(2)
            assert diff[1] > diff[0] > 0 > diff[2]
            for r in (k, Q(1)):
                assert r * diff[1] - diff[2] >= f * (avg[2] - r * avg[1]) > 0


def test_two_radii_inner_fraction_and_attainment():
    data = json.loads(s.m.OUT.read_bytes())
    assert {33, 40, 41, 49} <= set(data["faces"][1])
    rows = data["slopes_millionths"]
    for e in (110, 4110):
        bound = s.bounds(rows, e)
        limit = Q(*bound["flat_y_inside_middle_over_x_total_maximum"])
        assert limit < Q(977, 100000) and 1 / limit > Q(10241, 100)
        if e == 110:
            assert 1 / limit > 372
        # Linear inequality after clearing the secant denominator.
        # Check both radius endpoints and every independent reading corner.
        q = Q(rows[2][1] + e, rows[1][1] - e)
        for a, b, c, d in product((-e, e), repeat=4):
            for r in (Q(1), q):
                x = r * (rows[2][0] + a) - (rows[1][0] + b)
                y = r * (rows[2][1] + c) - (rows[1][1] + d)
                assert x > 0 and y <= limit * x

        # Sharp for just these four readings. Use squared radii 0,1,4,
        # equal totals and positive weights. Here all units are millionths.
        x2, y2 = rows[1][0] + e, rows[1][1] - e
        total = y2 / limit
        assert total > max(x2, y2) and 1 < q < 2
        for weights, values in (
            ((x2, total - x2, 0), (x2, rows[2][0] - e)),
            ((y2, 0, total - y2), (y2, rows[2][1] + e)),
        ):
            assert sum(weights) == total
            for r, expected in zip((Q(1), q), values, strict=True):
                assert (
                    sum(
                        w * max(0, r * r - u)
                        for w, u in zip(weights, (0, 1, 4), strict=True)
                    )
                    == expected * r
                )


def test_one_nonnegative_profile_for_the_whole_input_family():
    # Recover positive quadratic weights on three shells. Add a fourth
    # outside the survey to restore exactly equal total x and y prices.
    data = json.loads(s.m.OUT.read_bytes())
    radii = [Q(1), Q(21, 20), Q(21, 20) * Q(5001, 5000)]
    x = [r * r for r in radii]
    y = []
    for (a, b, p, n), r in zip(data["slopes_millionths"], radii, strict=True):
        middle = Q(p - n, 4)
        mat = np.array([[a, middle], [middle, b]], dtype=object) * Q(1, 1000000)
        y.append(r * mat)
    lo = (y[1] - y[0]) / (x[1] - x[0])
    hi = (y[2] - y[1]) / (x[2] - x[1])
    total = np.eye(2, dtype=int) * 6000
    patches = [y[0], lo - y[0], hi - lo, total - hi]
    for a in patches:
        assert a[0, 0] > 0 and a[0, 0] * a[1, 1] > a[0, 1] ** 2
    assert np.array_equal(sum(patches), total)
    for r, t, row in zip(radii, x, data["slopes_millionths"], strict=True):
        yhat = sum(
            max(0, t - u) * a for u, a in zip([0, x[0], x[1], 2], patches, strict=True)
        )
        for power, z in zip(data["impulses"], row, strict=True):
            assert abs((power @ yhat @ power) / r - z * Q(1, 1000000)) < Q(2, 1000000)
