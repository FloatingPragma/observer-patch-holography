"""Compare sharp-start inference to a separate stationary launch and to the spectrum."""

import json
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from ..rest_reference import beat
from . import sharp as sh

RAW = json.loads(Path(sh.__file__).with_suffix(".json").read_bytes())
DIRECT = json.loads(Path(sh.r.__file__).with_suffix(".json").read_bytes())
LINES = json.loads(Path(beat.__file__).with_suffix(".json").read_bytes())
INPUT = json.loads((beat.BASE / "long_13952.json").read_bytes())


def test_all_sharp_records_and_untuned_delays():
    check(sh.read(), RAW)
    assert RAW["electron_rest_energy"] is None
    for name, result in RAW["panels"].items():
        weights = result["waits"]
        assert min(weights) >= 0 and len(weights) <= 25
        assert abs(sum(weights) - 1) < 1e-14
        assert result["owners"] == DIRECT["panels"][name]["owners"]
        t = INPUT["panels"][name]
        site = int(t["charge_A"] == -3)
        line = LINES["panels"][name]
        blocks = beat.block_meters(
            line["h"], line["f"], t["birth_first"], np.pi/4, 1/108, -1j
        )
        for sign, block in enumerate(blocks):
            phases, modes = beat.multipliers(block)
            for d in sh.gaps(phases):
                assert abs(weights @ np.exp(1j*d*np.arange(len(weights)))) < 1e-13
            decoded = sh.decode(result["raw"], line[sh.SIGNS[sign]], sign, site)
            for (a, b), z in zip(decoded["weights"], modes[site], strict=True):
                assert a < abs(z)**2 < b
            lo, hi = decoded["first_response"]
            direct = DIRECT["panels"][name]["reading"]["gain"][sign][0]
            assert lo < direct - sh.r.GAIN_ERR < direct + sh.r.GAIN_ERR < hi
            assert hi - lo < 0.0009


def test_signs_separate_two_cancelling_readings():
    for name in ("panel_00", "panel_10"):
        a, b = RAW["panels"][name]["recovered"]
        assert abs(a["signed_gain"][0]) > 0.08
        np.testing.assert_allclose(
            np.add(a["signed_gain"], b["signed_gain"]), 0, atol=5*sh.ERROR, rtol=0
        )
    for name in ("panel_01", "panel_11"):
        a, b = RAW["panels"][name]["recovered"]
        assert max(abs(np.add(a["signed_gain"], b["signed_gain"]))) > 0.001


def test_incomplete_or_indistinguishable_series():
    raw = RAW["panels"]["panel_00"]["raw"]
    phases = LINES["panels"]["panel_00"]["even_phase"]
    with pytest.raises(ValueError, match="separate"):
        sh.decode(raw, (0.0, 0.5, 1.0), 0, 1)
    with pytest.raises(ValueError, match="Incomplete"):
        sh.decode(dict(raw, returns=raw["returns"][1:]), phases, 0, 1)
    with pytest.raises(ValueError, match="Unresolved"):
        sh.positive_weights([(0, 1)]*3)
