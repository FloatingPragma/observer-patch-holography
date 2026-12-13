"""Sharp launch frequencies, signs and the ambiguity of a contact clock."""

import json
from math import hypot, pi
from pathlib import Path

import numpy as np
import pytest

from ...runner import check
from . import formation_cost as m

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_archive():
    check(m.read(), DATA)
    assert DATA["issuer_counts"] == {"LU": 82204, "UL": 82388}
    assert DATA["common_integer_mean_floor"] > 0.78550
    assert min(DATA["mean_0_minus1"]) > DATA["common_integer_mean_floor"]
    assert DATA["absolute_rest_energy"] is None


def test_intervals_and_controls():
    rows = DATA["isolated"]
    for row in rows + DATA["controls"]:
        for k in ("gap", "excess"):
            a, b = row["inferred"][k]
            assert a < row["native"][k] < b
        if row in rows:
            a, b = row["inferred"]["folded"]
            assert a < row["native"]["gap"] < b
            assert row["terminal"]["p2"] > 0.997 and row["marked_second"] < 0.501
    mirror, alias = DATA["controls"]
    for k in ("p1", "p2"):
        assert mirror["terminal"][k] == pytest.approx(rows[0]["terminal"][k])
    assert mirror["terminal"]["odd"] > 0.525 > 0.475 > rows[0]["terminal"]["odd"]
    assert alias["inferred"]["folded"][1] < pi < alias["inferred"]["gap"][0]
    with pytest.raises(ValueError):
        m.infer(0, 0, 0.5)


def test_spectrum_and_lifts():
    for f in (-1000, -3, -2, -1, 0, 1, 70, 1000):
        z = np.array([[f * f / 108, -pi / 4], [-pi / 4, (f + 3) ** 2 / 108]])
        levels = np.linalg.eigvalsh(z)
        x, y = [m.summary(f, h) for h in (0, 1)]
        assert x["gap"] >= 2 * hypot(pi / 4, 1 / 72)
        assert x["excess"] * y["excess"] == pytest.approx((pi / 4) ** 2)
        for j, s in enumerate((x, y)):
            assert s["gap"] == pytest.approx(levels[1] - levels[0])
            assert s["excess"] == pytest.approx(z[j, j] - levels[0], abs=1e-10)
            if f in (0, -1):
                upper = s["excess"] / s["gap"]
                assert 0.74483596 < s["excess"] < 0.82816930
                assert (2 * pi - s["gap"]) * (1 - upper) > 2.2
