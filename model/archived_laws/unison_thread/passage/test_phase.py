"""Two readings on one delivery. Scores are attached only after all forecasts."""

from copy import deepcopy
import json
import numpy as np
import pytest
from . import phase, read, settle


def compare(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for k in x:
            compare(x[k], y[k])
    elif isinstance(x, list):
        for a, b in zip(x, y, strict=True):
            compare(a, b)
    elif isinstance(x, float):
        assert x == pytest.approx(y, abs=1e-7, rel=1e-8)
    else:
        assert x == y


def test_unknown_signs():
    blind = phase.evaluate()
    compare(blind, json.loads((phase.HERE / "calibration.json").read_bytes()))
    for run in blind.values():
        assert all("sign" not in r for r in run["rows"])
    result = phase.score(blind)
    compare(result, json.loads((phase.HERE / "phase.json").read_bytes()))
    assert all(r["positive"] and r["unit"] for r in result["starts"].values())
    assert all(all(t["above"].values()) for t in result["panels"].values())
    assert all(not t["primary"]["discrepancy"] for t in result["panels"].values())


def test_hold_appointment_differences_fixed():
    # Reader perturbations only. Constant offsets cannot calibrate phase.
    info, t, _ = settle.read("L2-1562001", phase.ROOT, True)
    rows = read.select(info, t["lab"])
    gain, se, original = phase.predictions(info, t, rows)
    shifted = deepcopy(t)
    for name in ("lo", "hi"):
        shifted[name] += np.linspace(-1, 1, t[name].shape[1])
    compare(list(phase.predictions(info, shifted, rows)), [gain, se, original])
    # Erasing all averages drops the fitted gain to zero. With no longitudinal
    # contribution the fitted and 'none' predictions now have to coincide.
    balanced = deepcopy(t)
    balanced["lo"] = (t["lo"] - t["hi"]) / 2
    balanced["hi"] = -balanced["lo"]
    g, _, rival = phase.predictions(info, balanced, rows)
    assert g == 0
    assert (
        max(abs(a["p"] - b["p"]) for a, b in zip(original, rival, strict=True)) > 0.05
    )
    for a, b in zip(original, rival, strict=True):
        assert b["p"] == pytest.approx(a["none"], abs=1e-9)
        for k in phase.ALL:
            assert b[k] == pytest.approx(a[k], abs=1e-9)


def test_wrong_booking():
    with pytest.raises(ValueError, match="wrong bookings"):
        settle.cases(phase.ROOT)
    with pytest.raises(ValueError, match="wrong bookings"):
        settle.cases(settle.ROOT, True)
