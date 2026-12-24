"""Replay both published header conventions and check the reserved questions."""

import json
from math import log, sqrt
from pathlib import Path
import pytest

from . import trial


def receipt(name):
    return json.loads(
        Path(__file__).with_name(name + ".json").read_text(encoding="utf-8")
    )


@pytest.mark.parametrize("arm", ["once", "twice", "corrected"])
def test_full_replay(arm):
    target = receipt("trial")
    assert target["atlas"] == trial.network.levels()[0][1].mesh[0]["native_sha256"]
    prior = None if arm == "corrected" else receipt("leak")[arm]["sha256"]
    assert (
        trial.arm(arm != "once", correct=arm == "corrected", prior=prior) == target[arm]
    )


def test_frozen_predictions():
    g = 1 / sqrt(5)

    def counts(arm, keys):
        rows = receipt("trial")[arm]["answers"]
        return [
            sum(rows[k][name] for k in keys)
            for name in ("aligned", "correct", "oblique", "total_sign")
        ]

    n, k, _, _ = counts("once", ["+", "-"])

    def close(k, n, expected, width=1, tests=6):
        assert abs(k / n - expected) <= width * sqrt(log(40 * tests) / (2 * n))

    close(k, n, (2 + 2 * g) / 3)
    for arm, j in [("twice", 6), ("corrected", 5)]:
        a, b, c, d = counts(arm, ["+-", "-+"])
        e, f, h, _ = counts(arm, ["++", "--"])
        assert a + c + e + h == 10240
        close(a + c, 10240, 0.4 if j == 6 else 1 - g, tests=j)
        assert a == b
        close(d, c, g, 2, j)
        close(f, e, 8 / 9 if j == 6 else 2 / 3, tests=j)
        close(b + f, a + e, 14 / 15 if j == 6 else 1 - g / 3, tests=j)
