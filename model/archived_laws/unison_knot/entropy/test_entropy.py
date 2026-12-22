import json
from math import log, sqrt
from pathlib import Path

import numpy as np
import pytest

from .. import cross, predict
from . import read


def test_receipts_and_normalized_forecasts():
    actual = json.loads(json.dumps(read.report()))
    expected = json.loads(Path(__file__).with_name("read.json").read_text())
    assert actual["receipts"] == expected["receipts"]
    for group, field in (("current", "by_gain"), ("detector", "by_dot")):
        rows = actual[group].pop(field)
        target = expected[group].pop(field)
        assert rows.keys() == target.keys()
        for name, data in rows.items():
            assert data.pop("counts") == target[name].pop("counts")
            assert data == pytest.approx(target[name], rel=1e-9, abs=0)
        assert actual[group] == pytest.approx(expected[group])
    assert actual["ideal"] == pytest.approx(expected["ideal"])
    for q, k, u, arm in cross.load():
        if k == 0:
            rays = {j: arm[1]["view"][1, j] for j in (12, 3)}
            p = predict.predict(arm, rays)
            np.testing.assert_allclose(
                p, read.table(-q * read.C, -0.25), rtol=0, atol=1e-12
            )


def test_reference_and_information():
    neutral = read.table(0, -0.25)
    assert read.information(neutral) == 0
    assert read.information(read.table(1)) == pytest.approx(log(2))
    for q in (-1, 1):
        p = read.table(-q * read.C, -0.25)
        assert np.sum((p - neutral) * np.log(neutral)) == pytest.approx(0)
        assert np.sum(p * np.log(p / neutral)) == pytest.approx(read.information(p))
        np.testing.assert_array_equal(p[::-1], read.table(q * read.C, -0.25))


def test_minimax_and_a_setting_dependent_control():
    gap = 1 + 1 / sqrt(5)
    limit = gap / (6 * (gap + 2 * read.C))
    product = read.A * read.B
    setting_independent = -2 * limit * product / gap

    # A different offset for the two panels makes this bound attainable.
    def errors(work_score, detector_score):
        current = [
            np.sum(work_score * read.table(-q * read.C, -0.25)) - q / 6 for q in (-1, 1)
        ]
        det = [np.sum(detector_score * read.table(c)) for c in (1, 1 - gap)]
        return [*current, *(det - np.mean(det))]

    np.testing.assert_allclose(
        np.abs(errors(setting_independent, setting_independent)), limit
    )
    # A label distinguishing the panels evades the conclusion. Its fitted
    # scale illustrates the restriction, with no independent price reading.
    np.testing.assert_allclose(errors(-product / (6 * read.C), 0), 0, atol=1e-15)
