"""Check matched and mismatched mass reconstructions, including parked stocks."""

from fractions import Fraction as F
import json
from itertools import product

import numpy as np
import pytest

from ... import dynamics
from ..row_19 import shared
from ..row_26 import entropy, screening
from ..row_27 import neighbour_phase, probe_work
from . import stress as s


def test_every_contact_report_is_blind_to_a_common_offset(monkeypatch):
    original = dynamics.Sector._generator

    def shifted(guide, active):
        occupied = sum(bool(v) for v in guide.initial)
        # At the junction 951 holds the missing upper throughout the parked arm.
        if guide.edges == neighbour_phase.EDGES:
            occupied += int(4 not in guide.initial)
        return original(guide, active) + 0.237 * occupied * np.eye(len(guide.words))

    monkeypatch.setattr(dynamics.Sector, "_generator", shifted)
    for module in [screening, shared, neighbour_phase, probe_work]:
        assert module.run() == json.loads(module.OUT.read_bytes())
    assert entropy.read() == json.loads(entropy.OUT.read_bytes())


def test_an_unpaid_parked_reference_is_resolvable(monkeypatch):
    original = dynamics.Sector._generator

    def live_only(guide, active):
        return original(guide, active) + 0.237 * sum(
            bool(v) for v in guide.initial
        ) * np.eye(len(guide.words))

    readings = neighbour_phase.readings(False)
    monkeypatch.setattr(dynamics.Sector, "_generator", live_only)
    n = neighbour_phase.TICKS.index(2)
    delta = np.array(neighbour_phase.readings(False)[n]) - readings[n]
    assert (delta[:, :2] == 0).all()
    assert np.max(abs(delta[:, 2:])) > 0.05 * neighbour_phase.UNIT


def test_moment_and_third_radius():
    for moment in [F(-1, 7), 0, F(2, 3)]:

        def slope(r):
            return 3 * r - moment / r

        assert s.energy(1, 2, slope(1), slope(2)) == 3
        assert s.predict(1, 2, 3, slope(1), slope(2)) == slope(3)
    receipt = s.read()
    assert receipt == json.loads(s.OUT.read_bytes())
    assert receipt["inferred_rest_energy"] is None
    y = F(receipt["repeated_contact_slope"])
    assert F(receipt["required_third"]) == y * F(11, 9)
    assert F(receipt["first_possible_common_error"]) == y / 15
    for a, b, c in product([F(1, 10**6), -F(1, 10**6)], repeat=3):
        assert s.predict(1, 2, 3, y + a, y + b) > y + c


def test_closed_total_and_boost_control():
    def observations(e, p):
        return [((5 * e - 4 * x) / F(3), (5 * e + 4 * x) / F(3)) for x in p]

    assert s.invariant_squared(5, observations(5, [0, 3, 0])) == 16
    assert s.invariant_squared(5, observations(5, [0, 0, -5])) == 0
    # Two opposite null signals have a massive total.
    assert s.invariant_squared(10, observations(10, [0, 0, 0])) == 100
    with pytest.raises(ValueError, match="different total"):
        s.invariant_squared(5, [(F(25, 9) * 5, F(25, 9) * 5)] * 3)
    with pytest.raises(ValueError, match="spacelike"):
        s.invariant_squared(5, observations(5, [6, 0, 0]))


def test_blank_and_increment():
    p = F(s.read()["conditional_mark_fraction"])
    for gain, blank in product([F(1, 9), F(3)], [0, F(11, 4)]):
        low = blank + gain * 7
        high = low + gain / 108
        marked = low + p * gain / 108
        assert s.weigh(blank, low, high, F(1, 108)) == 7
        assert (marked - low) / (high - low) == p
        if blank:
            assert s.weigh(0, low, high, F(1, 108)) != 7
    with pytest.raises(ValueError, match="unresolved"):
        s.weigh(0, 1, 1, 1)


def test_mark_delay_from_odd_work_and_charge_alone():
    # Start fresh at every delay. Dephasing leaves the electric reading
    # alone and takes the odd rate to one half in either arm.
    raw = json.loads(shared.OUT.read_bytes())
    results = s.read()
    for arm in ("low", "high"):
        for row, fraction in zip(
            raw["each"][arm]["free"],
            results[f"conditional_{arm}_fractions"],
            strict=True,
        ):
            odd = row[2] / raw["unit"]
            inferred = 108 * np.pi / 2 * (0.5 - odd)
            assert abs(inferred - float(F(fraction))) < 9e-11
    low = list(map(F, results["conditional_low_fractions"]))
    assert low[1] - low[3] > F(99996, 100000)
    assert F(1, 2) - low[0] > F(37, 10**7)
