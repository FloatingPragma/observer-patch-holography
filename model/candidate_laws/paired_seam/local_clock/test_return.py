"""Falsify the two readers with independent contact orders and apparatus changes."""

from dataclasses import astuple
from itertools import product
from math import hypot

import numpy as np
import pytest

from ..sector import Law
from .coincidence import Readings, forecast
from .echo import coincidences, evaluate, records
from .return_map import calibrate, response


def contains(band, value):
    assert band.low <= value <= band.high


@pytest.mark.parametrize("block,weight", [("colour", 4), ("weak", 6)])
@pytest.mark.parametrize("law", [
    Law(), Law(branch="repair"), Law(branch="repair", electric=2, imbalance=0.5),
    Law(hop=1.3, electric=0.7, imbalance=1.2),
])
def test_two_instruments_predict_withheld_counts(block, weight, law):
    readings, actual = coincidences(block, law)
    tables = records(block, law)
    rate = 2 * hypot(weight, 1)
    for error in (0, 1e-6):
        result = evaluate(tables, error)
        simple = forecast(readings, 100 * error)
        for out in (simple, result["split_costs"]):
            contains(out.imbalance, law.imbalance / rate)
            contains(out.electric, law.electric * law.charge(block)**2 / (2 * rate))
        contains(simple.clock, 0.22 * rate)
        contains(simple.fourth_home, actual)
        contains(result["one_visit"].clock, 0.22 * rate)
        contains(result["seven_single_prediction"], tables["seven_single"])
        witness = response(tables["zero"], tables["both_sides"])
        contains(result["split_costs"].withheld_amplitude, sum(witness.amplitude) / 2)
        for label in ("once", "twice", "one_side", "both_sides", "seven"):
            recovered = response(tables["zero"], tables[label], error)
            contains(recovered.singles(), tables[label + "_single"])


@pytest.mark.parametrize("block", ["colour", "weak"])
def test_tied_charge_costs_on_the_link_separate_on_the_star(block):
    a = Law(branch="repair")
    b = Law(branch="repair", electric=2, imbalance=0.5)
    x, y = [records(block, law) for law in (a, b)]
    for label in ("zero", "once", "twice", "seven"):
        assert np.max(abs(x[label] - y[label])) < 1e-12
    first, second = [forecast(coincidences(block, law)[0], 1e-4) for law in (a, b)]
    assert first.electric.high < second.electric.low
    assert first.imbalance.low > second.imbalance.high
    assert first.fourth_home.high < second.fourth_home.low


@pytest.mark.parametrize("block", ["colour", "weak"])
def test_intervening_electric_record_loses_the_relative_phase(block):
    twice = records(block, record=True)
    with pytest.raises(ValueError, match="Incompatible"):
        calibrate(twice["zero"], twice["once"], twice["twice"], 1e-6)
    data, _ = coincidences(block, record=True)
    d2 = 1 - 2 * data.first
    diff = d2 * (data.receiver_twice + data.empty_twice) - data.empty_twice * data.second
    assert abs(diff + data.empty_twice * data.first**2) < 1e-12
    with pytest.raises(ValueError, match="coherence"):
        forecast(data, 1e-4)
    reason = "nonnegative" if block == "colour" else "cross the branch"
    with pytest.raises(ValueError, match=reason):
        forecast(coincidences(block, pad=False)[0], 1e-6)


def test_all_error_box_corners_and_changed_pulse_calibration():
    rate = 2 * hypot(4, 1)
    for pulse in (0.18, 0.25, 0.29):
        data, answer = coincidences("colour", pulse=pulse)
        err = 5e-5
        for changes in product((-err, err), repeat=6):
            row = Readings(*(x + e for x, e in zip(astuple(data), changes, strict=True)))
            result = forecast(row, err)
            contains(result.clock, rate * pulse)
            contains(result.imbalance, 1 / rate)
            contains(result.electric, 2 / rate)
            contains(result.fourth_home, answer)
        with pytest.raises(ValueError):
            forecast(data, 0.25)


def test_detector_settings_can_change_without_giving_the_reader_axes():
    generator = np.random.default_rng(907)
    rate = 2 * hypot(6, 1)
    for step in (0.15, 0.21, 0.33):
        tables = records("weak", spacing=step)
        for _ in range(10):
            err = 1e-7
            shifted = {k: np.clip(v + generator.uniform(-err, err, v.shape), -1, 1)
                       if isinstance(v, np.ndarray) else v for k, v in tables.items()}
            out = evaluate(shifted, err)
            contains(out["split_costs"].imbalance, 1 / rate)
            contains(out["split_costs"].electric, 4.5 / rate)
            contains(out["seven_single_prediction"], tables["seven_single"])
