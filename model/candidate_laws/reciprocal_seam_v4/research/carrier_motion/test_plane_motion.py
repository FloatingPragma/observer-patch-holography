"""Reconstruct the pulses, check the private coordinate changes and try to break them."""

import json
from copy import deepcopy

import numpy as np
import pytest
from mpmath import mp

from . import plane_check as check
from . import plane_later as later
from . import plane_motion as reader
from . import plane_score as score
from . import plane_source as source
from .test_motion import saved


def test_receipts():
    for mod in (source, reader, later, score, check):
        assert json.loads(json.dumps(mod.make())) == saved(mod.__name__.split(".")[-1])


def test_signed_inverse_all_cuts():
    # Work directly in the apparatus chart. Compare after constructing
    # the rigid motion from the other, shared, receiver triangle.
    r = mp.clone()
    r.dps = 54
    origin = source.COMMON[0]
    dx, dy = [r.mpf(u) - v for u, v in zip(source.COMMON[1], origin, strict=True)]
    length = r.sqrt(dx**2 + dy**2)
    assert (source.COMMON[2][1] - origin[1]) * dx < (
        source.COMMON[2][0] - origin[0]
    ) * dy

    def observed(x):
        a, b, z = x
        return [(dx * a + dy * b) / length, (dy * a - dx * b) / length, hand * z]

    def enclosed(row, values):
        assert all(lo <= v <= hi for (lo, hi), v in zip(row, values, strict=True))

    cases = source.schedule()
    hand = r.sign(cases[0][3])
    for home in saved("plane_motion")["homes"].values():
        enclosed([home["tick"]], [r.mpf(1) / source.TICKS])
        for (xy, w, b, g, t, _), case in zip(cases, home["records"], strict=True):
            enclosed([case["width"], case["age"]], [w, t])
            velocity = [r.mpf(u) / w for u in (*b, g)]
            enclosed(case["velocity"], observed(velocity))
            for cut in case["path"]:
                pos = [
                    r.mpf(x) - o + (t + cut["step"]) * v
                    for x, o, v in zip((*xy, 0), (*origin, 0), velocity, strict=True)
                ]
                enclosed(cut["position"], observed(pos))


def test_no_reserved_odd_used():
    info = saved("plane_source")["homes"]["R"]
    row = info["cases"][0]
    modified = deepcopy(row)
    for entry in modified[1:]:
        entry[1] = [0, 0]
    gain, odd, _unit, points = reader.calibrate(info, source.DIGITS)

    def trial(x):
        return reader.forecast(
            reader.decode(points, gain, odd, x, source.DIGITS), points, gain, odd, 0
        )

    assert trial(row) == trial(modified)
    modified[0][1] = [-q for q in row[0][1]]
    assert trial(row) != trial(modified)


def test_squares_cannot_choose_the_side():
    a, b = source.schedule()[0:2]
    assert a != b
    for xy, w, beta, g, t, c in source.schedule():
        for wait in later.DATES:
            p, q = later.integrated((0.25, -0.75), wait, (xy, w, beta, g, t, c))
            h, j = later.integrated((0.25, -0.75), wait, (xy, w, beta, -g, t, c))
            assert p == h and q == -j
            assert (q == 0) == (g == 0)
    for lab in saved("plane_score")["checks"].values():
        assert lab["predictions"]["normal_reversal_rejected"] == 141


def test_prevent_clock_or_beacon_spoof():
    h = saved("plane_source")["homes"]["L"]
    wrong = deepcopy(h)
    wrong["pilots"]["delayed"][1] *= -1
    with pytest.raises(ValueError, match="time calibration"):
        reader.calibrate(wrong, source.DIGITS)
    wrong = deepcopy(h)
    wrong["pilots"]["links"][0] = h["pilots"]["zero"][0]
    with pytest.raises(ValueError, match="beacon"):
        reader.calibrate(wrong, source.DIGITS)


def test_placement_degeneracies():
    for p in [(1, 1), (0, 0)]:
        with pytest.raises(ValueError, match="circle"):
            reader.fit(
                [
                    [reader.iv.mpf(u) for u in pair]
                    for pair in [(0, 0), (1, 0), (0, 1), p]
                ],
                [1, 2, 2, 3],
            )
    with pytest.raises(ValueError, match="orientation"):
        reader.frame(
            [None] * 5 + [[reader.iv.mpf(i), reader.iv.mpf(0)] for i in range(3)]
        )


def test_unannounced_perturbation_and_relative_orientation():
    data = saved("plane_source")
    fit = saved("plane_motion")
    held = saved("plane_later")
    assert score.check_signs("L", data, fit, held)["held_complex"] == 4970
    held["calculated"]["L"][0][3][4][0][0] += 10**15
    with pytest.raises(AssertionError):
        score.check_signs("L", data, fit, held)
    report = saved("plane_score")
    assert report["unregistered_normal"] == 140
    assert report["distance_gap"] < 6e-9 and report["ranges"] == 40044


def test_spread_and_volume():
    # Independently integrate the radial law exactly and the polar angle
    # by quadrature. Resolve the narrowest forward lobe separately.
    r = mp.clone()
    r.dps = 28
    for v in (0, r.mpf(1) / 3, r.mpf(4095) / 4096):

        def average(f):
            return r.quad(f, [-1, 0, 0.95, 0.998, 0.9999, 1]) / 2

        norm = average(lambda z, v=v: 1 / (4 * (1 - v * z) ** 3))
        mean = average(lambda z, v=v: z / (4 * (1 - v * z) ** 3)) / norm
        angular = average(lambda z, v=v: 1 / (2 * (1 - v * z))) / norm
        delta = 1 - v * v
        assert abs(mean - v) < 1e-20
        expected = 2 * delta if not v else delta**2 * r.log((1 + v) / (1 - v)) / v
        assert abs(angular - expected) < 1e-20 and angular <= 2 * delta
    for lab in saved("plane_score")["checks"].values():
        grid = lab["cube"]
        assert grid["outside"] < 0.0095 and grid["separation"] > 1.9995
        assert grid["centres"] == 125 and min(grid["span"]) > 7.99


def test_actual_mode_rotation():
    # A single wave in the two independent shear coordinates.
    for j in [9, 10, 11]:
        a = np.sqrt(6) / 2**j
        r = 13.0
        m = 6 - 2 * (np.cos(r * a) + 2 * np.cos(r * a / 2))
        step = np.array([[1 - m / 9, 1 / 3], [-m / 3, 1]])
        theta = abs(np.angle(np.linalg.eigvals(step)[0]))
        assert abs(theta * 2**j - r) < 4 * a * a * r**3
    errors = np.array(saved("plane_check")["planar_check"]["errors_times_1e10"])
    assert (errors[0] > 5000).all() and not errors[-1].any()
    assert ((errors[:2] / errors[1:3]) > 3.98).all()


def test_click_probability():
    # Normalize the four derivative channels jointly, leaving no-click
    # in the denominator of the success probability.
    from fractions import Fraction as Q
    from math import factorial

    s = check.SIGMA
    v = Q(4095, 4096)
    lower = sum(Q(1, factorial(k)) for k in range(10))
    detected = 2 * lower * s * ((1 - s) ** 2 - v * v) / (1 - v * v) ** 2
    assert detected > Q(6796, 10000)
    assert detected * (1 - Q(95, 10000)) > Q(673, 1000)


def test_two_windows_and_odd_obstruction():
    from . import plane_window as w

    receipt = saved("plane_window")
    assert w.make() == receipt
    assert set(w.grid("L")).isdisjoint(w.grid("R"))
    for lab, row in receipt["homes"].items():
        grid = w.grid(lab)
        bank = row["weights"]
        assert len(set(grid)) == 64 and max(p[0] for p in grid) < 0
        # Independent complex matrix calculation, including both signs of y.
        pts = np.array(grid) / 32

        def gram(d):
            return (1 + 1j * d[..., 0]) ** 2 + (d[..., 1:] ** 2).sum(axis=-1)

        s = gram(pts[:, None, :] - pts[None, :, :])
        t = gram(pts) + 0.25
        c = np.array(bank) @ np.array([1, 1j]) / 2**20

        def loss(k, coeff, s=s, t=t):
            return (np.vdot(coeff, (1 / s**k) @ coeff - 2 / t**k).real) / k

        err = 1 + loss(1, c[0]) + loss(2, c[1])
        assert np.sqrt(err) < row["norm_error_millionths"] * 1e-6
        assert np.abs(c).sum() < row["sum_moduli_below"]
        assert np.sqrt(1 + loss(1, c[0])) >= 0.5
        assert np.sqrt(err) + np.abs(c).sum() * 1e-6 < (0.079 if lab == "L" else 0.098)
        # Wrong fourth-power sign cannot achieve the same bound.
        assert np.sqrt(1 + loss(1, c[0]) + loss(2, -c[1])) > 0.9


def test_window_answer_in_unknown_history():
    from . import plane_window as w

    for lab, row in saved("plane_window")["homes"].items():
        pts = w.grid(lab)
        for i in pts:
            assert w.pulse(i, 0.375)[0] == w.pulse(i, -0.375)[0]
        for g in (0.375, -0.375):
            forecast = w.response(pts, row["weights"], g)
            assert abs(forecast - w.target(g)) < 0.004
            assert abs(forecast - w.target(-g)) > 0.28
    assert abs(w.target(0.375) - w.target(-0.375)) > 0.287
