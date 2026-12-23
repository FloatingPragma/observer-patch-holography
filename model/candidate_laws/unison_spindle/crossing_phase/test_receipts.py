"""Check the evidence that supports the reported inferences."""

import json
from pathlib import Path
from math import log
import numpy as np
from . import pairs, records, delay, measure


def receipt(name):
    return json.loads(Path(__file__).with_name(name).read_bytes())


def test_calibration_and_accounting():
    main = receipt("measured.json")
    new = receipt("detector.json")
    panels = main["counts"].values()
    assert len(main["counts"]) == 2
    assert sum(c["bookings"] for c in panels) == new["bookings"] == 768
    assert sum(sum(c["marks"]) for c in panels) == main["trials"]
    assert 0 < new["pairs"] == main["reciprocal"]["certified"]
    assert (
        new["signs"]
        == 2 * new["pairs"]
        <= 2 * main["reciprocal"]["pairs"]
        <= main["trials"]
    )
    assert len(bytes.fromhex(new["manifest"])) == 32
    assert main["alpha"] <= 0.01 + 1.0e-12
    discrepancy = max(9 * main["max_difference"], main["max_four_sum"])
    assert np.isclose(
        main["tolerance"],
        measure.TOLERANCE + 2 * discrepancy + discrepancy**2,
        atol=1.0e-15,
        rtol=0.0,
    )
    assert main["tolerance"] < 1.0e-5
    for stage in ("3", "4"):
        for law in records.LAWS:
            test = main["tests"][stage][law]
            assert test["max_residual"] < 1.0e-6
            assert test["max_leakage"] >= 0.0
            for label, values in test["bounds"].items():
                theta = 2 * pairs.HALF if law == "spindle" and label == "opening" else 0
                assert -values["negative_sine"] <= np.sin(theta) <= values["sine"]
                assert 1 - np.cos(theta) <= values["deficit"]
    for k in delay.LOWER[1:]:
        counts = new["minimum"][f"{k}/{delay.N}"]
        assert 0 <= counts["informative"] <= main["trials"]
        assert 0 <= counts["exceptions"] <= counts["informative"]
        assert (counts["log_gain"] > log(1000)) == (counts["exceptions"] > 0)
        assert np.isclose(counts["exceptions"], counts["fraction"] * main["trials"])
