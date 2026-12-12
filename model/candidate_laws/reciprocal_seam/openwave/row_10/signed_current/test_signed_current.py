"""Cross-check the phase, charge-only inversion and archive contrast by separate rules."""

from copy import deepcopy
from fractions import Fraction as F
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.coupled.electric_audit import operator_state_tables
from . import compare, order


def load(name):
    return json.loads((order.HERE/f"{name}.json").read_bytes())


def test_probe_effects_and_phase():
    saved = load("readings")
    data = compare.calculate(saved["native"])
    for k in data:
        compare.check_equal(data[k], saved[k])
    # A cost-free rotation of a tag cannot change the measured rank.
    assert sum(data["effective"]["positive"]) == sum(data["effective"]["negative"]) == 1
    example = deepcopy(data["native"]["level1"])
    example["sharp"][4]["report"]["output"][0] = 0
    with pytest.raises(AssertionError):
        compare.masks(example)
    with pytest.raises(AssertionError):
        compare.controls({**example["controls"], "compensatedDouble": example["controls"]["one"]})


def test_withheld_and_moving_controls():
    menu, z = order.calibrations()
    data = load("order")
    for label, record in data["examples"].items():
        chart = int(label)
        allowed = {i: z[chart, i] for i in record["used"]}
        prediction = order.recover(menu, allowed.__getitem__)
        np.testing.assert_allclose(prediction["pred"], z[chart], atol=1e-10)
        assert prediction["wrong_z_max"] > .01
        with pytest.raises(ValueError):
            order.recover(menu, lambda i: 0.)
    # Reversing the charge axis leaves a Z,Z measurement unchanged.
    # This Born table is evaluated directly on the original chart unitaries.
    charts, pulses = operator_state_tables()
    for c, frame in enumerate(charts):
        weak = (frame.conj().T @ pulses @ frame)[:, 3:, 3:]
        for i in (0, 1):
            np.testing.assert_allclose(abs(weak[:, i, 1-i])**2, z[c], atol=1e-10)
    archive = load("archive")
    compare.check_equal(order.measure(archive), data)


def test_count_contrast():
    # The direction is determined by the native transition probabilities
    # directly. Do not consult the fitted coordinate system or direction flags.
    menu, calibration = order.calibrations()
    saved = load("archive")
    strata = order.ordered(saved)
    high, low, pairs = 0, 0, 0
    estimate = F(0)
    for (c, route, idx), a in strata.items():
        if idx < 25:
            continue
        rev = menu.index(menu[idx][::-1])
        diff = calibration[c, idx]-calibration[c, rev]
        if diff <= 1e-10:
            continue
        b = strata.get((c, route, rev), [])
        n = min(len(a), len(b))
        high += int(a[:n].sum())
        low += int(np.sum(b[:n]))
        estimate += F.from_float(float(diff))*n
        pairs += n
    reference = load("order")["primary"]
    assert (pairs, high, low) == (37838, 3660, 2829)
    assert (pairs, high, low) == (reference["pairs"], reference["high"], reference["low"])
    assert abs(float(estimate/pairs)-reference["predicted"]) < 1e-10
    assert 0 < reference["lower"] < reference["predicted"] < reference["upper"]
    assert sum(saved["grants_by_axes"]) == saved["formed_by_status"][1]
    assert saved["checked_zz"]-saved["outside"] == saved["complete"] == 127164
