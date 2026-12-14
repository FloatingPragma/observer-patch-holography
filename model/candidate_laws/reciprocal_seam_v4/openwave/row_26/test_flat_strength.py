"""Replay the mixed source, bracket the pull and construct both offset controls."""

import json
from math import asin, ceil, exp, pi, sqrt

from scipy.integrate import quad
from scipy.optimize import brentq

from . import flat_strength as m
from ..row_27 import tag_intervals as tags
from ...runner import check

DATA = json.loads(m.OUT.read_bytes())


def test_same_source():
    check(m.run(), DATA)
    c = m.patch_charge
    visits = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(visits)[0]))
    slope, weights = c.prepare()
    mix = (1 - m.FRACTION) * weights + m.FRACTION * c.RANKS / 26
    result = c.compare(mix, branches, visits)
    assert abs(result["repeat_at_16"] - DATA["repeat_at_16"]) < 1e-13
    assert abs((1 + 3 * result["odd"]) / 8 - DATA["pooled_contrast"]) < 1e-13
    # The local response is per continuing count, half the sweep price.
    d = DATA["conditional_no_offset"]
    action = pi / 2 * ((mix - weights) @ c.SPECTRUM)
    a, b = DATA["relative_action_per_count"]
    assert 0.001304 < a < action < b < 0.001330
    assert d["G_in_tick_units"][0] > 5.117
    assert 4 * slope / pi < 0.701 < 2 * pi / 5
    assert DATA["measured_G"] is DATA["measured_pull"] is None


def test_forecasts():
    d = DATA["conditional_no_offset"]
    lo, hi = d["scaled_acceleration"]
    assert d["radius_ratio_lower"] > 0.99923
    assert d["J_upper"] < 0.01707
    assert d["active_over_proper_lower"] > 0.9753
    assert 0.006508 < lo < hi < 0.006822
    q1, q2 = d["exterior_clock_and_sine_ratio"]
    assert 1.00329 < q1 < q2 < 1.00880
    for h in (2 * lo, 5 * hi):
        # Integrate azimuth using angular momentum measured at launch.
        impact = 0.5 / sqrt(1 - h)
        phi = quad(
            lambda x: impact / (x * sqrt(x * x - (1 - h / x) * impact**2)), 1, 2
        )[0]
        angle = asin(impact * sqrt(1 - h / 2) / 2)
        assert phi + angle - pi / 6 > d["bend_lower_radians"] > 0.00260


def test_offset_changes_the_reading():
    controls = DATA["synthetic"]
    radius = controls["flat_radius_in_ticks"]
    for label, row in controls["profiles"].items():
        k = row["radius_ratio"]

        def u(x, t):
            return 1 + (k**-3 - 1) * ((1 - t) * 13 * x**10 / 3 + t * 5 * x**12)

        def j(t):
            return quad(lambda x: (u(x, t) + 1 / u(x, t)) / 2, 0, 1)[0] - 1 / u(1, t)

        assert j(0) <= row["bracket"][0] < row["J"] < row["bracket"][1] <= j(1)
        t = brentq(lambda t: j(t) - row["J"], 0, 1)
        assert abs(quad(lambda x: 3 * x * x * u(x, t), 0, 1)[0] * k**3 - 1) < 1e-12
        exponent = (u(1, t) ** 2 - 1) / 32
        h = 1 - u(1, t) ** -2
        scaled = k * h / (2 * radius)
        assert scaled < row["scaled_acceleration_upper"]
        if label == "planck_tick":
            assert abs(row["G_in_tick_units"] - 1) < 1e-12
            assert scaled < 0.000627
        else:
            assert row["G_in_tick_units"] > 10
            assert 0.006508 < scaled < 0.006822
        leg = (
            k * radius * quad(lambda x: u(x, t) * exp(exponent * (1 - x**16)), 0, 1)[0]
        )
        for distance, z in [(radius, 1), (leg, exp(exponent))]:
            # Same zero-epoch sampled relay appointments as echo_energy.
            assert z < 129 / 128
            assert 130 * (z - 1) <= 0.165 and 0.165 + distance / 2 < 1
            assert ceil((1.165 + distance / 2) / z) == 2
            assert [
                ceil((s + 2 - s % 2) * z + distance / 2) for s in (0, 128, 2, 3, 4)
            ] == [3, 131, 5, 5, 7]
            assert 1 < 4 * z - 3 * distance / 2 < 2


def test_second_flat_volume():
    beam = json.loads(m.prompt_balance.OUT.read_bytes())
    p = DATA["conditional_no_offset"]["flat_area_in_nats"][0]
    assert 16 * beam["per_contact_scale"] - p < 0.413 < 0.659 < 0.21 * pi
    contrast = sum(beam["trials"]["reference"]["pooled_A_B"]) / 2
    target = contrast / 1.21
    assert 0.17268 < target < 0.17270
    c = m.patch_charge
    high = (8 * target - 1) / (3 * c.HIGH)
    assert 0 < high < 1
    a = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(a)[0]))
    rho = (1 - high) * branches[0] + high * branches[2]
    assert abs((1 + 3 * (3 - 4 * c.d.repeat(rho, a[0]))) / 8 - target) < 1e-12
    base, second = (
        2 * beam["per_contact_scale"] / contrast,
        2 * beam["per_contact_scale"] / target,
    )
    assert abs((second - base) / 0.21 - base) < 1e-12


def test_mixed_clock_with_first_record():
    # Start from the single mixed preparation. Carry both first outcomes to
    # the second trial, including their back action and without a reset.
    c = m.patch_charge
    gates = c.a.layer_matrices()
    branches = list(c.d.branches(c.d.setup(gates)[0]))
    weights = (1 - m.FRACTION) * c.prepare()[1] + m.FRACTION * c.RANKS / 26
    mixed = sum(w * t for w, t in zip(weights, branches, strict=True))
    rows = tags.experiment(mixed, gates)
    trial = next(r for r in rows["second"] if r["send"] == 128)
    held = trial["after_tag"]
    for bank, rate in [
        (rows["first_match"], 0.472845),
        (held["second_match"], 0.485884),
    ]:
        assert len(bank) == 4 and max(abs(a - b) for a, b in bank[:-1]) < 1e-12
        blank, tag = bank[-1]
        assert abs(blank - 1 / 3) < 1e-12 and abs(tag - rate) < 1e-6
        assert tag - blank > 0.139
    for i in [0, 1]:
        assert (
            abs(
                held["hit_and_match"][i]
                + held["miss_and_match"][i]
                - held["second_match"][-1][i]
            )
            < 1e-12
        )
    assert abs(held["without_first_read"][1] - held["second_match"][-1][1]) > 0.001
    first = len(rows["first_match"]) - 1
    assert (first, trial["read"]) == (3, 131)
    assert (trial["read"] - first + 1) / trial["send"] == 129 / 128
