"""Audit what the recoil receiver can decide and how the comparison fails."""

from copy import deepcopy

import numpy as np
import pytest

from ... import audit, guide
from .. import detector, read
from . import collision as c, counts, inference as f, score, terminal
from .__main__ import replay


@pytest.fixture(scope="module")
def panels():
    return replay()


def test_calibrations_and_all_held_questions(panels):
    data = counts.calibrate()
    for name, strength in (("native", 1.), ("transport", .8)):
        g, k = data[name]
        assert abs(g-strength*guide.RATE) < 1e-10
        assert abs(k-1/guide.PHASE_DENOMINATOR) < 1e-10
    rows, records = panels
    assert len(rows) == len(records) == 20
    questions = 0
    for result, raw in zip(rows, records, strict=True):
        name = result["control"]
        for table in raw["records"]["rows"]:
            # Individual bins and both signed and folded cumulative sums,
            # plus the selected reverse, leakage, clock and work questions.
            questions += 3*(table["charge"].size+table["colour"].size)+100
        questions += 7
        if name == "bypass":
            assert "no resolved positive increment" in result["unresolved"]
            continue
        strength = c.CONTROLS[name].get("strength", 1.)
        speed = c.CONTROLS[name].get("speed", c.bank.SLOPE)
        for x in audit.isolate(result["n"], steps=45):
            actual = guide.RATE*strength*np.sqrt(float(x))/4
            assert result["price"][0] < actual < result["price"][1]
            assert result["colour"]["price"][0] < actual < result["colour"]["price"][1]
        assert np.ptp(result["price"]) < 2.1e-4
        assert result["speed"][0] < speed < result["speed"][1]
        assert np.ptp(result["speed"]) < 8e-5
        assert bool(result["speed_agrees"]) == (name != "slower")
        assert bool(result["work_agrees"]) == (name != "slower")
        assert result["prediction"]["radius"] < .011
        assert result["prediction"]["leakage"] < .006
        held = result["held"]
        assert held["pitch_agrees"] and held["reflection_agrees"] and held["loss_agrees"]
        assert np.ptp(held["predicted_loss"]) < 1.5e-5
        marks = result["terminal"]
        assert marks["thirds"][0] < -3*result["side"] < marks["thirds"][1]
        assert marks["order_matches"] and marks["split_matches"] and marks["excludes_product"]
    assert questions < f.BUDGET


def test_recoil_reader_without_a_charged_spectrum_or_held_counts(panels, monkeypatch):
    result, raw = panels
    trial = raw[0]["records"]

    def forbidden(*args, **kwargs):
        raise AssertionError("Reader queried a charged spectrum")

    monkeypatch.setattr(c, "charged", forbidden)
    monkeypatch.setattr(c, "Collision", forbidden)
    monkeypatch.setattr(guide, "matrix", forbidden)
    monkeypatch.setattr(c.bank, "SLOPE", None)
    a = score.before(8, trial["calibration"], trial["rows"][:2])
    np.testing.assert_array_equal(a["price"], result[0]["price"])
    assert a["prediction"]["windows"] == [[-22, 24], [258, 284]]
    # Charge and colour are calibrated independently. A falsified last clock
    # fails the held energy prediction without changing the predicted windows.
    held = deepcopy(trial["rows"][-1])
    held["clock"][1] = held["clock"][0]
    wrong = score.after(8, trial["calibration"], a, held)
    assert not wrong["loss_agrees"] and wrong["pitch_agrees"]
    held["colour"][1] = held["colour"][0]
    with pytest.raises(read.Unresolved):
        score.after(8, trial["calibration"], a, held)
    held["charge"][1, 0] += 1
    with pytest.raises(ValueError):
        score.after(8, trial["calibration"], a, held)


def test_reflection_changes_with_contact_despite_price_overlap(panels):
    rows, raw = panels
    for i, j in ((0, 6), (1, 7), (10, 16), (11, 17)):
        assert read.intersects(rows[i]["price"], rows[j]["price"])
        old = rows[i]["prediction"]
        weak = rows[j]["prediction"]
        assert old["reflection"]-old["radius"] > weak["reflection"]+weak["radius"]
        assert not score.after(rows[j]["n"], raw[j]["records"]["calibration"], rows[i],
                               raw[j]["records"]["rows"][2])["reflection_agrees"]


def test_early_stop_needs_the_controller(panels):
    s = c.Collision(8, 192)
    w, tap = s.panel(1448)
    prob = (1+w @ np.sin(s.mark[:, None]*c.HARMONICS))/2
    table = counts.sample(np.random.default_rng(4077605827), (w, tap, prob))
    forecast = panels[0][0]
    full = score.after(8, (guide.RATE, 4e-7), forecast, table)
    assert full["loss_agrees"] and full["contact"] < -.0012
    assert not full["pitch_agrees"] and not full["reflection_agrees"]
    unpaid = score.after(8, (0., 0.), forecast, table)
    assert not unpaid["loss_agrees"]


def test_independent_tags_spoil_the_two_charge_comparison(panels):
    data = deepcopy(panels[1][0]["records"])
    detector_rows = data["terminal"]
    detector_rows["separated"][0] = detector_rows["separated"][1]
    detector_rows["order"][0] = detector.TRIALS//2
    got = terminal.identify(detector_rows, data["rows"][2], data["electric"])
    assert not got["order_matches"] and not got["split_matches"] and not got["excludes_product"]


def test_limiting_shapes_and_incompatible_measurements(panels):
    trial = panels[1][0]["records"]
    rows = [f.measured(data, 8, k, trial["calibration"])
            for data, k in zip(trial["rows"][:2], c.PITCHES[:2], strict=True)]
    for z in (0., 1.):
        models = []
        for r in rows:
            v = r["v"]
            kernel = abs(v) if z == 0 else v**2/2
            models.append(dict(r, gain=.3*((r["weights"][1]-r["weights"][0]) @ kernel)))
        with pytest.raises(read.Unresolved, match="limiting"):
            f.fit(models)
    with pytest.raises(read.Unresolved, match="Incompatible"):
        f.fit([rows[0], dict(rows[1], gain=2.)])
