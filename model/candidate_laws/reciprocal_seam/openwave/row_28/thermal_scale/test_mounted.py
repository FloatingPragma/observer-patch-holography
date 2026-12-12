"""The permitted provenance difference cannot hide a changed reading."""

from copy import deepcopy
import json

import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.thermal_scale import mounted


def test_exact_difference():
    frozen = mounted.check.read("beacon_observation/results.json", mounted.FROZEN)
    with pytest.raises(AssertionError):
        mounted.compare(frozen, frozen)
    current = deepcopy(frozen)
    current["archive"]["material_sha256"]["rows.u8"] = mounted.CURRENT
    saved = json.loads(mounted.PATH.read_text())
    for key, value in mounted.compare(frozen, current).items():
        assert saved[key] == value
    for key in ("rows.u8", "keys.u64"):
        changed = deepcopy(current)
        changed["archive"]["material_sha256"][key] = "0" * 64
        with pytest.raises(AssertionError):
            mounted.compare(frozen, changed)
    current["passive_instrument"]["clock_panels"][2]["clicks"][9][0] += 1
    with pytest.raises(AssertionError):
        mounted.compare(frozen, current)
