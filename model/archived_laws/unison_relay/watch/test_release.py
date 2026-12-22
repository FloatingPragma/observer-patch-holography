"""A second trace of the post-release witness and independent controls."""

import json
from math import acos, degrees, sqrt
import numpy as np
import pytest
from ..echo.test_echo import compare
from ..belt import mail_runs
from . import patch, release, runs


def test_prefix():
    r = release.report()
    compare(r, json.loads((runs.HERE / "release.json").read_bytes()))
    # Cross-check end loads against the moving hand recovered separately.
    rows = json.loads((runs.HERE / "second.json").read_bytes())["rows"]
    row = next(x for x in rows if x["key"] == r["key"])
    legs = row["V"]["legs"]
    assert [b for k, a, b in legs if k == 172] == [6, 0, 4, 3]
    assert [b for k, a, b in legs if k == 173] == [8, 17, 12]
    for close in r["closes"]:
        for name, channel in (("V", "vacancy"), ("D", "double")):
            assert [b for k, a, b in row[name]["legs"] if k <= close["write"]][
                -1
            ] == close[channel]
    assert r["bounds"]["prompt"] > 2.3494
    assert r["bounds"]["common_latency"] > 2.0137


def test_shared_middle_is_essential():
    i, _, _ = next(arm for k, arm in mail_runs.load() if k == "108")
    gram = np.array(json.loads(patch.CHART.read_bytes())["gram"])
    faces = i["faces"]
    before, after = release.comparison(gram, faces)
    # A fictitious reassignment of the middle vertex loses the contradiction.
    short = degrees(acos(1 / sqrt(5)))
    assert degrees(acos(before[0][2])) == pytest.approx(short)
    assert degrees(acos(after[1][2])) == pytest.approx(short)
    assert short / 71 < 1  # hemisphere, 71 degrees per period fits all visible bins
    for t, lag in [(36, 1), (60, 1), (72, 2), (108, 2), (120, 2), (144, 3), (180, 3)]:
        assert lag - 1 < t / 71 <= lag

    # Check the inequality numerically at every combination of corner and
    # edge-midpoint endpoints and a dense grid of shared middle directions.
    def normalized(home, n):
        w = np.zeros(((n + 1) * (n + 2) // 2, 12))
        w[:, faces[home]] = [
            (a, b, n - a - b) for a in range(n + 1) for b in range(n + 1 - a)
        ]
        return w / np.sqrt(((w @ gram) * w).sum(1))[:, None]

    middle = normalized(3, 40)
    angles = [
        np.rad2deg(np.arccos(middle @ gram @ normalized(j, 2).T)).min(1)
        for j in (15, 12)
    ]
    assert np.min(np.minimum(angles, 144).sum(axis=0)) > 169
    with pytest.raises(ValueError, match="angular obstruction"):
        bad = gram.copy()
        bad[0, 3] = bad[3, 0] = 1 / sqrt(5)
        release.comparison(bad, faces)
