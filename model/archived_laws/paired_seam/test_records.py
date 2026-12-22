"""Tests that only expose the comparisons to the estimator."""

from dataclasses import replace
from math import pi, sqrt

import numpy as np
import pytest

from .cell import corner
from .clock import compatible
from .experiment import forecast, release, run, seam
from .reader import Comparison, infer, phase, radius, resolve
from .sector import Law


def calibrate(law, stop=0.3):
    return {name: seam(law, name, stop) for name in ("colour", "weak")}


@pytest.mark.parametrize("rates", [
    Law(), Law(hop=0.87, electric=1.27, imbalance=0.33),
    Law(hop=1.2, electric=0, imbalance=0), Law(electric=0.4, imbalance=2.1),
])
def test_records_recover_changed_rates(rates):
    reports = calibrate(rates)
    cc, cw = (infer(r) for r in reports.values())
    u, k = resolve(cc.cost, cw.cost)
    assert abs(u.low - rates.imbalance / 4) < 1e-12
    assert abs(k.low - rates.electric / 4) < 1e-12
    for name in reports:
        assert abs(infer(reports[name]).hop.low - rates.hop / 4) < 1e-12
        peer = seam(rates, name, 0.3, owner=1)
        assert np.allclose(peer.split, reports[name].split)
        assert abs(peer.y_plus - reports[name].y_plus) < 1e-12


def test_separate_inventory_and_field_costs_only_when_charges_differ():
    a, b = Law(branch="repair"), Law(branch="repair", imbalance=0, electric=3)
    for name in ("colour", "weak"):
        for s in (0.25, 0.39, 0.62):
            assert seam(a, name, s) == seam(b, name, s)
        report = seam(a, name, 0.3)
        assert abs(infer(report).cost.low - 0.375) < 1e-12
        assert seam(Law(), name, 0.3).split != report.split


def test_first_turn_is_a_premise_and_blind_records_fail():
    with pytest.raises(ValueError):
        phase(0.5, 0.5)
    with pytest.raises(ValueError):
        infer(Comparison((0.0, 0.5, 0.5, 0.5, 0.5), 0.61, 0.65))
    report = seam(Law(), "weak", 0.30)
    with pytest.raises(ValueError):
        infer(replace(report, split=(0.4,) * 5))
    with pytest.raises(ValueError):
        infer(report, 0.3)
    with pytest.raises(ValueError):
        seam(Law(), "missing", 0.30)


def test_multiple_material_periods_and_finite_precision():
    short = calibrate(Law())
    later = {k: seam(Law(), k, 11.57, owner=1) for k in short}
    assert abs(infer(short["colour"]).rate.low - 5 / 4) < 1e-12
    assert abs(infer(short["weak"]).rate.low - sqrt(185) / 8) < 1e-12
    for shots, count in [(10**6, 6), (10**7, 1)]:
        error = radius(shots, 28)
        cal = {k: infer(v, error) for k, v in short.items()}
        cover = compatible(cal, later, 16, error)
        assert len(cover) == count
        assert any(lo <= 46.28 <= hi for lo, hi in cover)
    # A full extra turn of the port hand looks identical in the two
    # quadratures, but it does not fool the material comparisons.
    shifted = seam(Law(), "weak", 11.57 + pi / 2)
    assert abs(shifted.x_plus - later["weak"].x_plus) < 1e-12
    mixed = dict(later, weak=shifted)
    alternatives = compatible(cal, mixed, 16, error)
    assert len(alternatives) == 2  # later aliases survive at this precision
    assert all(lo > 70 for lo, _ in alternatives)
    assert not compatible({k: infer(v) for k, v in short.items()}, mixed, 16)


def test_forecast_does_not_read_endpoint_or_visibility_information():
    calibration = calibrate(Law())
    owners = corner(1, 0)
    record = release(Law(), "weak", owners, 0.42)
    for visibility in (0.1, 0.7, 1.0):
        hands = [0.5 + visibility * (v - 0.5) for v in record.plus]
        expected = forecast(calibration, "weak", owners, hands)
        assert np.linalg.norm(expected - record.probabilities, 1) < 1e-11


def test_faces_and_interventions_on_the_seam():
    results = run()
    for face in results["faces"]:
        assert face["variation"] < 1e-11
        assert face["other_branch_variation"] > 0.13
        owners, block = face["owners"], face["block"]
        p = np.array(face["record"].probabilities)
        assert abs(p.sum() - 1) < 1e-12
        for law, cut in [(Law(loop=0), 0), (Law(), 1)]:
            control = release(law, block, owners, 0.67, cut=cut)
            assert np.linalg.norm(p - control.probabilities, 1) > 1e-5
