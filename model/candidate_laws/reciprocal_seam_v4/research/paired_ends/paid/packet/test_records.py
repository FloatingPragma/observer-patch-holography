"""Audit what the banks can infer from counts without access to the simulator."""

from copy import deepcopy

import numpy as np
import pytest

from ... import audit, guide
from .. import detector, read
from . import bank as b, reader
from .__main__ import CONTROLS, replay


@pytest.fixture(scope="module")
def pointer():
    return replay(1.)


def test_price_flight_and_exchange(pointer):
    reports, records = pointer
    assert len(reports) == len(records) == 16
    for row in reports:
        assert all(z["consistent"] for z in row["accounts"])
        if row["law"] == "slower":
            assert row["admission"] is row["work"] is None
            continue
        assert row["consistent"]
        strength = .75 if row["law"] == "weaker" else 1.
        for value in audit.isolate(row["n"], steps=45):
            truth = np.sqrt(float(value))*guide.RATE*strength/4
            for key in ("work", "admission"):
                lo, hi = row[key]
                assert lo < truth < hi and hi-lo < 4e-5
        assert row["charge"][0] < -3*row["side"] < row["charge"][1]
        held = row["delivery"]
        assert held["work_matches"] and held["turn_matches"] and held["field_matches"]
        assert held["fee"][0] < b.OFFSET*row["side"] < held["fee"][1]
        assert held["forecast"][1]-held["forecast"][0] < 2e-5
        flight = row["flight"]
        assert flight["agrees"] and flight["excludes_product"]
        assert flight["joint_allowance"] < .005
        assert flight["captured"][0] > .97
        assert flight["captured"][1] > (.88 if strength < 1 else .959)
        assert flight["captured"][2] < .00002
        expected = np.ones((3, 2, 3), dtype=bool)
        if row["law"] == "reflected":
            expected[:2, :, 2] = False
        np.testing.assert_array_equal(flight["passed"], expected)


def test_count_only_reader_and_controls(pointer, monkeypatch):
    _, data = pointer
    row = data[0]

    def forbidden(*args, **kwargs):
        raise AssertionError("Reader queried the preparation or its spectrum")

    monkeypatch.setattr(b, "bank", forbidden)
    monkeypatch.setattr(b, "OFFSET", None)
    monkeypatch.setattr(guide, "matrix", forbidden)
    assert reader.infer(row)["consistent"]
    failed = deepcopy(row)
    failed["prices"][0]["total"][:, 1] = detector.TRIALS//2
    assert not reader.infer(failed)["consistent"]
    for key in ("single", "double"):
        failed = deepcopy(row)
        del failed["prices"][0][key]
        with pytest.raises(ValueError):
            reader.infer(failed)
    failed = deepcopy(row)
    failed["delivery"]["single"][:, 1] = detector.TRIALS//2
    with pytest.raises(read.Unresolved):
        reader.infer(failed)
    failed = deepcopy(row)
    failed["flight"]["turns"][0, 0, 1] = 0
    failed["segment"][1] = 0
    outcome = reader.infer(failed)
    assert not outcome["delivery"]["turn_matches"] and not outcome["delivery"]["field_matches"]


def test_preparation_and_error_budget():
    for n in (8, 10):
        w = np.linalg.svd(np.eye(n)-2*np.eye(n, k=-1))[0][:, -1]
        assert min(np.linalg.norm(b.profile(n)-s*w) for s in (-1, 1)) < 3e-9
        for k in (*b.PITCHES, b.FLIGHT):
            wave = b.wave(n, k)
            change = 2**n*guide.RATE/8*np.sum((1-np.cos(wave))**2, axis=1)
            assert change.max() < (2e-9 if k == b.FLIGHT else 1.1e-8)
            for options in CONTROLS.values():
                active = b.bank(n, k, **options)
                small = active.energy.min(axis=1)
                assert small.max() < .68 and np.ptp(small) < .036
                assert .5 < active.admit < .98
                assert np.max(active.energy) < 610
                spill = np.where(active.energy > 1., active.weights, 0.).sum(axis=1)
                assert np.max(spill) < 1e-14
                assert np.all((active.energy < 1.).sum(axis=1) == 1)
    phases = np.linspace(-.35, .35, 1000)
    reconstructed = np.sin(np.outer(phases, b.HARMONICS)) @ reader.harmonics()
    assert abs(reconstructed-phases).max() < 1e-10


def test_no_free_postselection(pointer):
    reports, raw = pointer
    for row, record in zip(reports, raw, strict=True):
        options = CONTROLS[row["law"]]
        for j, k in enumerate([*b.PITCHES, b.PITCHES[0], b.FLIGHT]):
            signal = b.bank(row["n"], k, **options)
            angle = guide.RATE if j == 2 else 2*guide.RATE
            outcomes = signal.bill(angle)
            actual = sum(x["prob"]*x["switch"] for x in outcomes)
            bill = row["accounts"][j]
            assert abs(bill["switch"]-actual) < bill["tolerance"]
            if j != 2:
                paid_misses = sum(x["prob"]*x["switch"] for x in outcomes if x["sign"] <= 0)
                assert paid_misses > .01
        assert sum(record["half"]["flags"]) == detector.TRIALS


def test_pointer_width_and_localization(pointer):
    ideal, raw = replay()
    sharp, resolved = replay(1/1024)
    broad, metered = pointer
    for external, narrow, wide in zip(ideal, sharp, broad, strict=True):
        if external["law"] != "ordinary":
            continue
        assert read.intersects(*[trial["work"] for trial in (external, narrow, wide)])
        assert np.all(external["flight"]["passed"])
        assert not narrow["flight"]["resolved"]
        assert narrow["flight"]["captured"][0] < .15
        assert abs(np.diff(narrow["flight"]["captured"][1:]).item()) < 2e-6

    def count(value):
        if isinstance(value, np.ndarray):
            return value.size
        if isinstance(value, (list, dict)):
            parts = value.values() if isinstance(value, dict) else value
            return sum(map(count, parts))
        return 0

    assert count([raw, resolved, metered]) < read.BUDGET
