"""Independent comparison using chords, optical dates and arbitrary gains."""

import itertools
from math import atan, exp

import numpy as np
import pytest

from . import rail_circle as r
from .test_motion import same, saved


def test_receipt():
    same(r.make(), saved("rail_circle"))


def test_all_corners_on_two_unit_circles():
    d = saved("rail_circle")
    for name, b in saved("rail_clock")["panels"].items():
        g = d["panels"][name]
        sets = {"circle": [], "interval": []}
        gain = [1, 0.3, 4.9, 1.5]
        for s in itertools.product(*(b["times"][i] for i in d["visits"])):
            for mode, angles in [
                ("circle", [2 * atan((t - 0.82) / 0.7) for t in s]),
                (
                    "interval",
                    [2 * atan(exp(2 * np.pi * (t - 0.3))) - np.pi / 2 for t in s],
                ),
            ]:
                Y = np.exp(1j * np.asarray(angles))
                K = {
                    (i, j): gain[i] * gain[j] / abs(Y[i] - Y[j]) ** 2
                    for i, j in itertools.combinations(range(4), 2)
                }
                sets[mode].append(np.sqrt(K[0, 1] * K[2, 3] / (K[0, 2] * K[1, 3])))
        for key, v in sets.items():
            assert [min(v), max(v)] == pytest.approx(g[key])
        assert max(sets["circle"]) < min(sets["interval"])
        assert 0.30 < g["ratio_error_limit"] < 0.34
        assert 0.15 < g["covariance_error_limit"] < 0.16
        q = 1.15 / 0.85
        assert q * g["circle"][1] < g["interval"][0] / q


def test_distinct_appointments_required():
    with pytest.raises(ValueError):
        r.ends([(0, 1), (1, 2), (2, 3), (3, 4)], 0)


def test_reconstruct_clock_without_gains():
    u = np.array([-0.2, 0.3, 0.37, 0.4, 0.8, 1.9, 3.1])
    g = np.array([3, 2, 8, 1, 6, 1, 0.5])
    d = np.abs(u[:, None] - u) * g[:, None] * g
    y, _f, err = r.projective(d)
    assert err < 1e-12
    assert y[0] == 0 and y[-1] == 1
    for k in itertools.combinations(range(len(u)), 4):
        assert r.ratio(u[list(k)]) == pytest.approx(r.ratio([y[i] for i in k]))
    d[1, 3] = d[3, 1] = d[1, 3] + 0.123
    assert r.projective(d)[2] == pytest.approx(0.123)


def test_raw_electric_bin_is_not_an_optical_current():
    for h, a in saved("rail_motion")["panels"].items():
        P = np.array(a["probabilities"])[:, 0]
        d = P[3 * np.abs(np.arange(4)[:, None] - np.arange(4))] ** (-0.25)
        np.fill_diagonal(d, 0)
        z = saved("rail_circle")["panels"][h]["G_control"]
        ratio = (d[0, 1] * d[2, 3] + d[0, 3] * d[1, 2]) / (d[0, 2] * d[1, 3])
        assert ratio >= z["ptolemy_factor_lower"] > 1.77
        assert z["minimum_relative_covariance_change"] > 0.27
