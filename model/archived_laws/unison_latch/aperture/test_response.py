"""Independent checks on the two remote responses and on the later sign."""

from math import log, sqrt
import json
import numpy as np
import pytest

from ...unison_reply import front
from . import read, acquire as A


def test_all_remote_readings():
    data = read.report()
    old = json.loads((A.HERE / "read.json").read_bytes())
    assert data["receipt"] == old["receipt"]
    assert len(data["cases"]) == 8 and data["writes"] == 44
    assert data["words"] == [40, 30, 28]
    assert data["probabilities"] == [0.5, 0.25, 0.25]
    assert data["remote"]["counts"] == [2, 1, 1]
    assert data["remote"]["gap"] == pytest.approx(0)
    assert data["extended"]["counts"] == [3, 1, 1]
    assert data["extended"]["gap"] == pytest.approx(
        log(5) - 1.5 * log(2) - 0.5 * log(3)
    )
    for v, w in zip(data["cases"], old["cases"], strict=True):
        assert v.pop("area") == pytest.approx(w.pop("area"))
        assert v == w
        assert v["blind"] == 1
        assert (v["remote"] != [1, 1]) == (v["word6"] == 40)
    assert data["area_point_spread"] < 1e-10
    assert data["min_eta_if_using_whole_shell"] > 96000


def test_remote_only_and_later_sign():
    runs = {a: r for a, _, r in A.load()}
    answers = set()
    for arm, (i, t, _) in runs.items():
        w = front._words(i)[1]
        labs = t["lab"][1]
        # Read via the other end of each link.
        left = int(w[11, list(labs[11]).index(10)] // 27)
        right = int(w[12, list(labs[12]).index(13)] // 27)
        remote = (left, right)
        answers.add(remote)
        np.testing.assert_allclose(
            30 * sqrt(3), read.measure(i, t)[1], atol=1e-9, rtol=0
        )
        for k in set(range(20)) - {9, 10, 13}:
            w[k] = 0
        assert read.remote(w, labs) == (remote, 1)
    assert answers == {(1, 1), (0, 1), (1, 0)}
    i, t, h = runs[1, 1, 0]
    j, u, g = runs[1, 1, 1]
    assert i == j
    for name in t:
        np.testing.assert_array_equal(t[name][2:], u[name][2:])
    np.testing.assert_array_equal(np.argwhere(h != g), [[2, 16]])


def test_phase_survives_an_unchanged_load():
    from . import thresholds

    result = thresholds.report()
    archived = json.loads((A.HERE / "thresholds.json").read_bytes())
    assert result["receipt"] == archived["receipt"]
    assert result["intervals"] == archived["intervals"]
    assert result["intervals"]["5"][0] == result["intervals"]["5"][1]
    assert 0.3504 < result["difference16"][0] < result["difference16"][1] < 0.3505
    for b, v in zip(result["intervals"]["16"], result["paths"], strict=True):
        assert b[0] < v["carry"] < b[1]
        for k in ("skip_idle_pulses", "reset"):
            assert not b[0] <= v[k] <= b[1]
