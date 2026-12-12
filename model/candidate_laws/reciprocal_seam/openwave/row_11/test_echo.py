"""Reconstruct counts and compare independently priced placements."""

import json
import math

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_11.echo import compare


def close(a, b, rel, absolute):
    """Equal records; numbers agree to the tolerance, since BLAS builds differ in the last bits."""
    if isinstance(a, dict):
        return isinstance(b, dict) and a.keys() == b.keys() and all(close(a[k], b[k], rel, absolute) for k in a)
    if isinstance(a, list):
        return isinstance(b, list) and len(a) == len(b) and all(close(x, y, rel, absolute) for x, y in zip(a, b))
    numbers = all(isinstance(x, (int, float)) and not isinstance(x, bool) for x in (a, b))
    if numbers and (isinstance(a, float) or isinstance(b, float)):
        return math.isclose(a, b, rel_tol=rel, abs_tol=absolute)
    return a == b


def test_two_circuits():
    receipt = json.loads((compare.HERE / "readings.json").read_text())
    assert close(compare.rounded(compare.run()), receipt, 1e-12, 1e-15)
    c = receipt["trials"]["charged"]
    assert c["rounded_OW_match"]
    assert c["phase"] == "-2/9" and c["neutral_reference_phase"] == "-1/6"
    assert receipt["trials"]["neutral"]["phase"] == "0"
    predicted = [
        (1 + math.sqrt(2) * math.cos(2 * math.pi * j / 3 - 2 / 9)) ** 2 / 6
        for j in range(3)
    ]
    p = np.array(c["ports_by_tag"])
    assert np.allclose(p[:, 0], predicted, atol=1e-12, rtol=0)
    assert np.allclose(np.sort(p, axis=0), np.sort(predicted)[:, None])
    assert max(c["neutral_reference"]) / min(c["neutral_reference"]) < 600
    placement = c["placement"]
    assert placement["bright_port_meter_minima"] == pytest.approx(predicted)
    lo, mid, hi = placement["fixed_tag_minima"]
    assert hi == mid and mid - lo == pytest.approx(1.5)
    assert all(max(row) == min(row) for row in placement["transfer_work"])


def test_delivery_requires_the_field_word():
    data = json.loads((compare.HERE / "tours.json").read_text())
    data["checks"]["charged"][1]["after_cycle_and_delivery"]["field"][0] += 1
    with pytest.raises(AssertionError):
        compare.delivered(data, "charged")
