"""Verify the original controls independently of the phase and order readers."""

import base64
import json
from math import log
from pathlib import Path
import zlib

import numpy as np
import pytest

from . import last_check, prefix, readout

HERE = Path(__file__).parent


def decoded(info):
    return (
        np.frombuffer(zlib.decompress(base64.b64decode(info["records"])), dtype="u1")
        .reshape(20, -1, 3)
        .astype(int)
    )


def test_signal_and_distinct_activation():
    data = prefix.load()
    gains = []
    letters = []
    _, ref, _ = data["zero"]
    for label in ("zero", "plus", "minus", "both"):
        i, t, h = data[label]
        w = decoded(i)
        assert i["passes"] == 12
        assert h[1, 11] == (-1 if label == "both" else 1)
        assert t["lab"][2, 10, 0] == t["lab"][2, 16, 2] == 11
        assert w[10, 2, 0] == w[16, 2, 2]
        letters.append(int(w[10, 2, 0]))
        for k in ("rate", "lo", "hi", "close"):
            np.testing.assert_array_equal(t[k], ref[k])
        per_edge = {}
        for home in range(20):
            for a in range(12):
                for s, p in enumerate(t["lab"][a, home].tolist()):
                    if home < p:
                        code = w[home, a, s]
                        other = w[p, a, t["lab"][a, p].tolist().index(home)]
                        step = code // 3 % 3 - code // 27
                        assert step == other // 27 - other // 3 % 3
                        per_edge[home, p, a] = step
        assert len(per_edge) == 360
        gains.append(per_edge)
    assert letters == [40, 40, 40, 30]
    assert all(x == gains[0] for x in gains)

    def entropy(t):
        return -sum(a * log(a) for a in (0.75 - t, 0.25 + t))

    result = readout.report()
    actual = result["phase"]["joint"]["slope"]
    assert actual == pytest.approx((entropy(1e-5) - entropy(-1e-5)) / 2e-5, abs=1e-8)
    assert result["controls"]["through3"]["local"]["slope"] == 0
    assert result["controls"]["through3"]["word"]["slope"] == pytest.approx(log(2))
    assert not result["front"]["a"]["appointment_path"]
    assert not result["front"]["b"]["appointment_path"]
    assert result["front"]["same_past_slots_and_words4"]
    assert result["front"]["conditional_meter_accuracy"] == pytest.approx(
        0.53628, abs=0.0001
    )
    assert result["phase"] == json.loads((HERE / "readout.json").read_bytes())["phase"]


def test_known_sixteen_words_and_last_control():
    data = prefix.load()
    assert [decoded(data[k][0])[16, 2, 2] for k in ("none", "9", "10", "both")] == [
        40,
        28,
        40,
        30,
    ]
    res = last_check.report()
    assert res == json.loads((HERE / "last_check.json").read_text())
    assert len(res) == 20 and sum("visits" in x["reply"] for x in res.values()) == 12
    matched = [
        (x["reply"]["word"], x["thread"]["word"]) for x in res.values() if "thread" in x
    ]
    assert matched == [(30, 30), (40, 40)]
