"""Separate checks of the calibrated line, both entropy readers and optical control."""

import json
from fractions import Fraction
from math import log, pi

import numpy as np
import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.entropy.response.optical import (
    frozen as f,
)


@pytest.fixture(scope="module")
def checked():
    actual = json.loads(json.dumps(f.result()))
    assert actual == json.loads((f.HERE / "receipt.json").read_text())
    assert actual["archive_YZ_current"] == -3
    assert actual["route_XBYZD"] == [14224917, 14224919, 14224950, 14224956, 14224951]
    return actual


@pytest.mark.parametrize("key", ["small", "wide"])
def test_conditional_law_and_entropy(checked, key):
    r = checked[key]
    es = np.array(r["E"])
    n = np.array(r["n"])
    labels = np.unique(np.r_[es, es + 3])
    channel = np.array(
        [[(2 * int(j == e) + int(j == e + 3)) / 3 for e in es] for j in labels]
    )
    assert len(labels) == r["F_support_size"]
    assert np.linalg.matrix_rank(channel) == 8

    def entropy(p):
        return -p @ np.log(p)

    def input_law(t):
        return np.full(8, 1 / 8) + t * n

    def value(t):
        return entropy(channel @ input_law(t))

    def slope(t):
        return -(channel @ n) @ np.log(channel @ input_law(t))

    assert slope(0) == pytest.approx(r["H_F_derivative"], abs=1e-12)
    assert (value(1e-6) - value(-1e-6)) / 2e-6 == pytest.approx(slope(0), abs=8e-9)
    coin = entropy(np.array([1 / 3, 2 / 3]))
    q = r["terminal_channel"]
    best = q["maximizing_t"]
    assert abs(slope(best)) < 1e-11
    assert slope(best - 0.0001) > 0 > slope(best + 0.0001)
    assert value(best) - coin == pytest.approx(q["constrained_capacity_F"], abs=1e-12)
    assert value(best) - value(0) == pytest.approx(q["unsaturated_nats"], abs=1e-12)
    assert entropy(input_law(best)) < log(8)
    for trial in r["trials"]:
        p = input_law(trial["t"])
        assert p.sum() == pytest.approx(1) and p.min() > 0
        assert p @ es == pytest.approx(-1.5, abs=1e-12)
        assert p @ (es**2 / 18) == pytest.approx(
            float(Fraction(r["initial_and_final_mean_link_energy"])), abs=1e-11
        )
        assert (channel @ p) @ (labels**2 / 18) == pytest.approx(
            p @ (es**2 / 18), abs=1e-11
        )
        assert value(trial["t"]) == pytest.approx(trial["H_F"], abs=1e-12)
        assert entropy(np.r_[2 * p / 3, p / 3]) == pytest.approx(
            trial["H_EF"], abs=1e-12
        )


@pytest.mark.parametrize("key", ["small", "wide"])
def test_late_charge_recovers_one_parameter(checked, key):
    r = checked[key]
    a, b, c = r["trials"]
    assert a["B7_colour"] > b["B7_colour"] > c["B7_colour"]
    assert a["H_EF"] < b["H_EF"] > c["H_EF"]
    for u in [a, c]:
        diff = u["B7_colour"] - b["B7_colour"]
        assert diff / r["B7_colour_derivative"] == pytest.approx(u["t"], abs=2e-7)
        assert b["B9_colour"] + r["held_over_calibration"] * diff == pytest.approx(
            u["B9_colour"], abs=2e-12
        )
    if key == "wide":
        assert a["B7_colour"] - c["B7_colour"] > 0.0112
        assert a["B9_colour"] - c["B9_colour"] > 0.0338


def test_equal_means_single_reference(checked):
    r = checked["common"]
    a, b = (checked[k] for k in ("small", "wide"))
    es = np.array(r["E"])

    def vector(entry):
        d = dict(zip(entry["E"], entry["n"], strict=True))
        return np.array([d.get(e, 0) for e in es])

    z = r["B7_blind_combination_small_plus_wide"]
    shift = vector(a) + z[1] * vector(b)
    matrix = np.array(
        [[w[f"B{stop}_colour_derivative"] for w in (a, b)] for stop in (7, 9)]
    )
    assert np.linalg.det(matrix) == pytest.approx(r["B7_B9_determinant"], abs=1e-17)
    assert abs((matrix @ z)[0]) < 1e-18
    assert (matrix @ z)[1] == pytest.approx(r["B7_blind_B9_derivative"], abs=1e-16)
    labels = np.unique(np.r_[es, es + 3])
    channel = np.array(
        [[(2 * int(j == e) + int(j == e + 3)) / 3 for e in es] for j in labels]
    )
    ref = np.full(14, 1 / 14)
    assert -(channel @ shift) @ np.log(channel @ ref) == pytest.approx(
        r["B7_blind_H_F_derivative"], abs=1e-12
    )
    assert abs(shift.sum()) < 1e-12
    for sign in (-1, 1):
        p = ref + sign * shift / 32
        assert p.min() > 0
        assert p @ es == pytest.approx(-1.5)
        assert p @ (es**2) == pytest.approx(ref @ (es**2))


def test_same_volume_and_all_radial_times_but_different_areas():
    # Auxiliary geometry. Dimensionless ℓ=1 and K=1/4.
    nodes, weights = np.polynomial.legendre.leggauss(64)
    x = (nodes + 1) / 2

    def amplitude(r, k):
        return (2 * np.sin(r / 2)) ** 2 + k * r**4 * (7 * r * r - 5) / 2

    def read(k):
        assert np.min(amplitude(x, k)) > 0
        volume = 2 * pi * (weights @ amplitude(x, k))
        area = 4 * pi * amplitude(1, k)
        rim = 2 * pi * np.sqrt(amplitude(1, k))
        # Central outgoing and return radial null readings.
        times = np.array(
            [r * (weights @ (1 / np.cos(x * r / 2))) for r in (0.2, 0.6, 1.0)]
        )
        return volume, area, rim, times

    v, a, c, t = read(0)
    for k in [-0.1, 0.1]:
        w, b, d, u = read(k)
        assert w == pytest.approx(v, abs=2e-14)
        np.testing.assert_array_equal(u, t)
        assert b - a == pytest.approx(4 * pi * k)
        assert (d - c) * (d + c) == pytest.approx(pi * (b - a))
