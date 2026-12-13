"""Independent contact matrices, calibration refusal and transfer checks."""

from itertools import product
import json
from math import cos, pi

import numpy as np
import pytest
from scipy.linalg import expm

from . import one_calibration as m

SAVED = json.loads((m.ROOT / "one_calibration.json").read_bytes())


def test_all_unused_returns():
    m.check(m.read(), SAVED)
    assert SAVED["rest_energy"] is None
    fit = SAVED["fit"]
    assert fit["angle_upper"] < 3.045 < 3.050 < fit["first_alias_lower"]
    assert fit["exchange"][0] < pi / 4 < fit["exchange"][1]
    assert fit["absolute_chi"][0] < 1 / 108 < fit["absolute_chi"][1]
    guide = json.loads((m.ROOT / "guide.json").read_bytes())
    local = json.loads((m.ROOT / "staggered.json").read_bytes())
    fields = 0
    for key, panel in SAVED["trials"].items():
        expected = m.predict(fit, int(key))
        for k, v in expected.items():
            m.check(v, panel[k])
        assert all(panel["guide_held"]) and all(panel["local_held"])
        fields += len(panel["guide_held"]) + len(panel["local_held"])
        assert panel["wrong_count"] == [True, False, False, False, False, False]
        assert not any(panel["other_background"])
        (late,) = guide["panels"][key]["late_solutions"]
        assert m.match([late["inertia"]], [panel["compensated_inertia"]]) == [True]
        for rows, intervals in [
            (guide["panels"][key]["native"], panel["guide"]),
            (local["panels"][key]["home"], panel["local"]),
        ]:
            for (yes, no), (a, b) in zip(rows, intervals, strict=True):
                assert a <= yes / (yes + no) <= b
    assert fields == 34


def test_external_cell_and_rival():
    cell = json.loads((m.ROOT.parent / "onset/gauge_route.json").read_bytes())
    for name in ("registered", "noisy"):
        for n, bands in enumerate(SAVED["delivery"], 1):
            readings = cell[name][f"B{n}"]["sharp"]
            assert len(readings) == 5
            for value, (lo, hi) in zip(readings, bands, strict=True):
                assert lo < value <= hi
    assert cell["noisy"]["A1"]["plus"] < cell["registered"]["A1"]["plus"] - 0.0001
    for g, chi in product(SAVED["fit"]["exchange"], SAVED["fit"]["absolute_chi"]):
        for n, bands in enumerate(SAVED["delivery"], 1):
            for q, (lo, hi) in zip((1, 1, 1, 0, -3), bands, strict=True):
                h = np.array([[g, -g], [-g, g + q * q * chi]])
                assert lo <= abs(expm(-1j * n * h)[1, 0]) ** 2 <= hi + 1e-14


def test_first_alias_and_missing_branch():
    alt = SAVED["alternate_contact"]
    assert alt["w0"] > pi / 2
    p, b = m.local(alt["g"], alt["d"])
    a = 1 - p
    rates = [a * a, a**4 + (2 * p * a) ** 2 - 4 * p * a**3 * cos(2 * b)]
    for (lo, hi), v in zip(map(m.guide.bounds, SAVED["readings"]), rates, strict=True):
        assert lo < v < hi
    assert 0.548 < alt["first_zero"] < 0.549
    assert SAVED["trials"]["0"]["local"][0][1] < 0.251
    n = m.guide.TRIALS
    # A second observation implying a much larger folded phase
    # cannot exclude the reflected root by this bound.
    with pytest.raises(ValueError, match="ambiguity"):
        m.calibration([[n // 4, 3 * n // 4], [n // 4, 3 * n // 4]])
    with pytest.raises(ValueError):
        m.calibration([[n, 0], [n, 0]])
    with pytest.raises(ValueError):
        m.match([], [[0, 1]])
