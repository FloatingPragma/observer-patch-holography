"""Check the random-panel calibration and a deliberately broken closing meter."""

import json
from pathlib import Path

import numpy as np
import pytest

from . import acquire, natural


def test_native_panel_replay():
    expected = json.loads(Path(natural.__file__).with_suffix(".json").read_text())
    report = natural.report()
    assert report.keys() == expected.keys()
    for key in ("receipt", "field_reader", "close_only_allowance"):
        assert report[key] == expected[key]
    for panel in ("active", "undepleted"):
        r = report[panel]
        assert r == pytest.approx(expected[panel], rel=1e-10, abs=1e-8)
        assert r["starts"] == 32 and r["initial_consents"] == 2
        assert r["contacts"] == 30 * r["writes"]
        assert r["max_debit_error"] < 1e-8
        assert r["positive"] + r["negative"] == r["transfers"]
        assert r["rival_excluded"] + r["rival_unresolved_transfers"] == r["transfers"]
        assert r["summed_reserve"] > r["summed_impulse"] > 0
        assert r["whole_field_excluded_writes"] > 0
        target = r["summed_impulse"] if panel == "active" else 0
        assert r["summed_probe_debit"] == pytest.approx(target, abs=1e-8)


def test_blind_and_corrupt_closes():
    with pytest.raises(ValueError, match="blind"):
        natural.infer(0.0, 1.0, 1.0, 1.0)
    _, _, (info, tape, _) = next(acquire.load("fit"))
    # At 3–4 on the opening the strict gain costs +1/12. Test with
    # no detector signs, no supplied seed and no loop readouts.
    partial = {k: tape[k].copy() for k in ("lo", "hi", "lab", "close")}
    first = next(natural.contacts(info, partial))
    assert first["gain"][3] == 1
    assert first["debit"][3] == pytest.approx(1 / 12)
    partial["close"][0, 3] += np.sign(partial["lo"][0, 3] + partial["hi"][0, 3]) * 0.2
    broken = next(natural.contacts(info, partial))
    assert broken["high"][3] < 1 / 12
    assert first["whole"] == broken["whole"]
