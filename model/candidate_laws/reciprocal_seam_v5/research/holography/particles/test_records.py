"""Check the registered cohorts, withholding and data custody."""

import json
import os
from pathlib import Path

import numpy as np
import pytest

from . import detectors, journals, pairs, pulse, replay


def test_rebuild_views_from_masked_counts():
    observed = journals.report()
    assert observed == json.loads(replay.FILE.read_bytes())["openings"]
    for name, n in (("pairs", 704), ("paths", 38)):
        folds = observed[name]
        assert [f["unique"] for f in folds] == [n, n, 0, 0, n, n, 0]
        assert [f["slot_and_count"] for f in folds] == [n, 0, 0, 0, n, 0, 0]
        assert max(f["shift_matches"] for f in folds) <= 2


def test_predictor_has_no_slot_for_a_seventh_receiver():
    (blocks, _), _ = journals.registered()
    full = blocks[0].copy()
    with pytest.raises(ValueError):
        journals.predict(full, 0)
    for i in range(7):
        masked = np.delete(full, i, axis=1)
        _, forward = journals.predict(masked, i)
        _, backward = journals.predict(masked[::-1], i)
        assert forward == backward[::-1]
        assert all(tuple(row[i]) in menu for row, menu in zip(full, forward, strict=True))
        if i in (2, 3, 6):
            assert all(len(set(t for t, _ in menu)) > 1 for menu in forward)
    masked[0, 0, 1] = 9
    with pytest.raises(ValueError):
        journals.predict(masked, 6)


def test_pair_forecast_and_false_calibration():
    samples = pairs.pair_window.samples()
    for row in samples:
        (lo, hi), estimates = pairs.forecast(row[4:6])
        _, w = pairs.pair_window.law(abs(row[2]-row[3]))
        assert lo <= w <= hi
        # The locally bundled comparison is the first end, kept separate
        # from the other home's full replay.
        for hits, (value, allowance) in zip(row[6:], estimates, strict=True):
            assert abs(hits/pairs.N-value) < allowance
    with pytest.raises(ValueError):
        pairs.contact([pairs.N//2]*3)


def test_withheld_shift_and_alternative_contrast():
    five, held = pulse.design(4)
    rates = np.atleast_2d(five[:, 0])
    _, initial, accepted = pulse.blind(rates, held[:, 0])
    assert accepted.tolist() == [[False, False, True]]
    inputs = np.stack((rates[0], five @ pulse.ex.SCALAR))
    arms, _, fits = pulse.blind(inputs, np.r_[held[0, 0], held @ pulse.ex.SCALAR])
    charges = pulse.centre_charges(arms, fits)
    assert charges[-3].tolist() == [True, True]
    assert charges[1].tolist() == [False, True]
    assert not charges[0].any()
    _, before, changed = pulse.blind(rates, held[:, 0]+.001)
    assert np.array_equal(initial, before)
    assert not changed.any()


def test_refuse_substitution(tmp_path):
    where = tmp_path/"docs/LSS/data/reciprocal_seam_v5/world"
    where.mkdir(parents=True)
    (where/"mass-pairs.json").write_bytes(b"{}")
    with pytest.raises(ValueError, match="Check mass-pairs"):
        detectors.index(tmp_path, "mass-pairs")


def test_world_replay():
    root = Path(os.environ.get("OPH_LDC_ROOT", "../large-defect-collider"))
    if "OPH_LDC_ROOT" not in os.environ and not root.is_dir():
        pytest.skip("Set OPH_LDC_ROOT to the pinned Collider checkout")
    result = replay.compact(replay.readings(root))
    expected = json.loads(replay.FILE.read_bytes())
    # compact() rounds these fitted weights to ten decimal places. Two
    # linear algebra backends can land on adjacent sides of a half unit.
    for group in expected["ordinary"]["groups"]:
        group["symmetric"] = pytest.approx(group["symmetric"], rel=0, abs=1.001e-10)
    assert result == expected
