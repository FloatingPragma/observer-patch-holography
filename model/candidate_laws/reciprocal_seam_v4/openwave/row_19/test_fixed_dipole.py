"""Use the deposited directional probabilities as a conditional aperture comparison."""

from fractions import Fraction as F
import json
from math import atanh, log, pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import sky_dipole as d
from ..row_26 import compact_current as pulse

STAR = F(1, 2)
GUARD = F(13, 320)
SAVED = json.loads(d.OUT.read_text())


def test_every_fixed_centre_bin_and_stop():
    # Include bin edges, with one sweep on either side of the primitive.
    step = F(1, d.N)
    origin = F(d.sky.signs.ORIGIN)
    lo, hi = (origin + i * step / 2 for i in (693, 759))
    assert max(abs(lo / STAR - 1), abs(hi / STAR - 1)) == GUARD
    margins = []
    for m in [STAR - 8 * step, STAR + 8 * step]:
        for w in map(F, d.RADII):
            for r in [F(0), F(1, 4), STAR]:
                reach = m * w + STAR * r
                assert (
                    origin < m - reach
                    and m + reach < origin + d.STOPS[-1].item() * step
                )
                margins.append(abs(w - STAR * r / m) - max(1 - lo / m, hi / m - 1))
    assert min(margins) == F(1, 236)


def test_directed_reading_transfers_but_scalar_does_not():
    for trial in SAVED["trials"]:
        for survey in trial["surveys"]:
            w = survey["w"]
            radii = d.sky.PROFILES[survey["profile"]]
            for old in survey["observations"]:
                m = old["epoch"]
                fixed = [r * float(STAR) / m for r in radii]
                new = d.observation(fixed, w, m, trial["shift"])
                for key in ("directed", "no_clock"):
                    assert abs(new[key] - old[key]) < 2e-14
                assert abs(new["scalar"] - old["scalar"]) > 1e-8
                energy = trial["moments"][1]
                target = energy * sum(1 / max(w, r) for r in fixed) / len(fixed)
                assert abs(d.read(new, "scalar") / m - target) < 5e-9


def test_open_diamonds_and_stationary_time_window():
    u, _, v = d.RADII
    # Extremal tips in units of m_star. Verify the strict gaps by squaring.
    assert (1 - F(u)) < (1 + F(u)) * (1 - GUARD) ** 2
    assert (1 + F(v)) < (1 - F(v)) * (F(5, 4) - GUARD) ** 2
    delta = float(GUARD)
    left = max(log(1 + delta) - atanh(u), log(0.75 + delta) + atanh(v))
    right = min(log(1 - delta) + atanh(u), log(1.25 - delta) - atanh(v))
    assert left < -0.02276 < 0 < 0.000358 < right
    assert right - left < atanh(v) - atanh(u)
    # A closer exterior fails to leave the outer diamond in vacuum.
    q = sqrt(1 - v**2)
    t, size = 0.5 / q - 0.5, 0.5 * v / q
    distance = 0.5 * 0.20 - size + 0.001
    assert distance > 0
    assert pulse.jet(t + distance, d.sky.WIDTH)[0] == 0
    assert abs(pulse.jet(t - distance, d.sky.WIDTH)[0]) > 0.01


def test_weighted_entropy_from_separate_apertures():
    for trial in SAVED["trials"]:
        for name, radii in d.sky.PROFILES.items():
            count = radii.count(0)
            slopes = []
            for survey in trial["surveys"]:
                if survey["profile"] != name:
                    continue
                w = survey["w"]
                q = sqrt(1 - w**2)
                a, b = 0.5 * (1 - w) / q, 0.5 * (1 + w) / q
                i, g = d.sky.signs.shape(d.sky.WIDTH, d.N, trial["shift"])
                times = d.sky.signs.ORIGIN + (i[0] - 1 + np.arange(g.size + 2)) / d.N
                h = np.convolve(g, [1, 0, -1]) * d.N / 2
                y = (
                    2
                    * pi**2
                    * count
                    * ((times - a) * (b - times) @ h**2)
                    / ((b - a) * d.N)
                )
                inferred = (
                    d.compare(survey["observations"])["slope"] * len(radii) * w**2
                )
                slopes.append((1 / q, w * y / (2 * q), inferred))
            assert len(slopes) == 3
            for x, y, _ in slopes[1:]:
                assert (
                    abs(y - slopes[0][1] - pi * slopes[0][2] * (x - slopes[0][0]))
                    < 1e-9
                )


def test_distinct_continuum_cost_and_guarded_shift():
    # Direct continuous velocity-energy integral. Keep the shift fixed in clock units.
    b = d.sky.WIDTH
    mass = 2 * pi * quad(lambda t: pulse.odd(t, b) ** 2, 0, b)[0]
    assert mass / 2 == pytest.approx(14.202166, abs=1e-6, rel=0)
    for trial in SAVED["trials"]:
        shift = trial["shift"]
        assert 2 * (b + abs(shift)) < float(GUARD)
        assert mass * (0.5 + shift) > trial["moments"][1] + 0.38
