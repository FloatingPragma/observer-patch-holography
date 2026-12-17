"""Check physical inputs independently of any fitted clock or emitter."""

from math import log, pi

import numpy as np

from . import rail_nature as n
from .rail_motion import read


def test_receiver_bounds_without_assuming_fit():
    d = read("rail_nature")
    assert d == n.make()
    t = d["nature"]
    rate = n.C / t["horizon_m"]
    assert abs(4 * pi * t["horizon_m"] ** 2 / (20 * 4**202 * n.LP**2) - n.AREA) < 1e-12
    assert abs(t["required_P"] - 1.60094) < 1e-5
    assert t["max_fraction_if_past_10"] < 0.139
    assert abs(t["dust_vacuum_age_check_Gyr"] - 13.797) < 0.023
    for T, s in zip(
        t["direct_A_echo_screen_Gyr"], read("rail_proper")["modular_step"], strict=True
    ):
        assert abs(T * n.GYR * rate - 4 * pi * s) < 1e-12
    for row in d["relative_tracks"].values():
        assert row["convex_min_duration_ratio"] > 1.61
        assert row["constant_tide_gap_1_3"] > 0.896


def test_fixed_alphabet_slack_is_kl():
    for row in read("rail_nature")["capacity"].values():
        p = np.array(row["report"])
        q = np.array([1, 1, 1, 1, 7]) / 11
        S = -p @ np.log(p)
        Q = p[-1] * log(7)
        assert abs(log(11) - S - Q - p @ np.log(p / q)) < 1e-13
        assert row["entropy_gain_nats"][0] > 0.3834
        assert row["exterior_loss_nats"][0] > 0.8716
        assert row["minimum_slack_nats"] > 0.485
        assert row["unchanged_exterior_alphabet"] == 7
