"""Reconstruct synthetic chords by direct null integration, then vary the interior."""

from fractions import Fraction as F
import json
from math import acos, cos, pi, sin, sqrt

from scipy.integrate import quad

from . import chord_survey as c


def integrate(fn, hi=1):
    return quad(fn, 0, hi, epsabs=1e-12, epsrel=1e-12)[0]


def test_optical_vs_proper():
    # dℓ = R N U dw. Same null propagation at either lapse.
    radius = 1.7

    def u(w):
        return 1 + 0.4 * w * w

    def angle(b):
        return 2 * integrate(lambda x: u(b / cos(x)), acos(b))

    def mean(lapse):
        def integrand(a):
            b = sin(a)

            def path(x):
                w = sqrt(x * x + b * b)
                return u(w) * lapse(w) ** 3

            return 4 * radius * b * cos(a) * integrate(path, cos(a))

        return integrate(integrand, pi / 2)

    raw = mean(lambda w: 1)
    sweep = integrate(lambda b: 3 * b * b * angle(b))
    assert abs(raw - radius * sweep) < 1e-11
    for s in (-1, 1):

        def lapse(w, s=s):
            return 1 + s * w * w * (1 - w * w) / 2

        measured = mean(lapse)
        proper = 4 * radius * integrate(lambda w: w * w * u(w) * lapse(w) ** 3)
        assert abs(measured - proper) < 1e-11
        assert s * (measured - raw) > 0.2


def test_replay_and_direct_rays():
    data = c.read()
    assert data == json.loads(c.OUT.read_bytes())
    assert data["observed_optical_records"] is None
    unit = data["synthetic_unit"]
    for name, records in data["controls"].items():
        for row in records:
            area = row["area"] / unit
            radius = sqrt(area)
            # Recover curvature from the deposited time and bearing *without*
            # the matched-volume premise, then integrate both ray paths.
            t, phi = [x / unit for x in row["trial_08"]]
            angle, fit, v = c.invert(t, phi, 0.8)
            assert abs(fit - radius) < 2e-9

            def u(w, angle=angle):
                return 1 / sqrt(1 - (sin(angle) * w) ** 2)

            assert abs(3 * fit**3 * integrate(lambda w: w * w * u(w)) - 1) < 1e-8
            assert abs(v - 1) < 1e-8
            for b, k in [(0.8, "trial_08"), (0.6, "held_06")]:
                time = (
                    2
                    * fit
                    * integrate(lambda x: u(sqrt(x * x + b * b)), sqrt(1 - b * b))
                )
                sweep = 2 * integrate(lambda x: u(b / cos(x)), acos(b))
                for x, y in zip((time, sweep), row[k], strict=True):
                    assert abs(x - y / unit) < 2e-9
            values = [pi] + [x / unit for x in row["interior_angles"]] + [0]
            assert all(x > y for x, y in zip(values, values[1:]))
            for i, p in enumerate(values[1:-1], 1):
                b = (i / c.BINS) ** (1 / 3)
                assert abs(p - 2 * integrate(lambda x: u(b / cos(x)), acos(b))) < 2e-9
            lo, hi = [0.75 * sum(v) / c.BINS for v in (values[1:], values[:-1])]
            assert lo < row["normalized_sweep"] / unit < hi
            assert (hi - lo) / 2 + 0.00075 < float(F(data["strict_error_below"]))
            assert ((lo + hi) / 2 < 1.266) == (name == "reciprocal")


def test_hidden_inside_first_turn():
    record = json.loads(c.OUT.read_bytes())["altered_interior"]
    d = 0.8

    def bump(x):
        return (x / d) ** 2 * max(0, 1 - (x / d) ** 2) ** 3

    gain = 3 * integrate(lambda w: w * w * bump(w), d)
    assert abs(gain - float(F(record["volume_excess_in_euclidean_rim_units"]))) < 1e-12
    for b in (0.8, 0.6):
        gap = 2 * integrate(lambda x: bump(b / cos(x)), acos(b / d))
        if b == d:
            assert gap == 0 and integrate(lambda x: bump(sqrt(x * x + b * b)), 0.6) == 0
        else:
            assert (
                gap > 0.037 and abs(gap - record["held_angle_change"] / c.UNIT) < 1e-9
            )
