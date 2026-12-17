"""Different implementations of the same observed count and projection."""

import json
from math import exp, sqrt

import numpy as np

from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyflight import (
    shared as s,
)


def test_single_history():
    rng = np.random.default_rng(20261217)
    z, t = rng.integers(0, 2, size=(2, 4096), dtype=np.int64)
    answers = []
    q = n = 0
    for j in range(len(z)):
        if j % 2 == 1:
            q += t[j - 1] - t[j]
            if q == 0 or z[j - 1] != z[j]:
                n += 1
                q = 0
        answers.append(n)
    got = s.dates(z, t)
    assert list(got) == answers
    for mask in (z == 0, z == 1):
        for tape in (got, np.arange(len(z)), np.cumsum(z)):
            m = s.spans(tape, mask)
            assert m["elapsed"] + m["leading"] + m["trailing"] == tape[-1]


def test_observed():
    rows = s.run()
    assert rows == json.loads((s.f.HERE / "shared.json").read_text())
    for x in rows["cases"]:
        y = x["target_y"]
        assert abs(x["log_readout"] - y) < 0.005
        assert abs(x["relative_rate"] - x["expected_rate"]) < 0.006
        assert abs(x["raw_scaled_difference"] - x["optical_radius"]) < 0.009
        for z, sign in zip(x["arrival_dates"], (-1, 1), strict=True):
            assert abs(z["mean"] - exp(sign * y) / sqrt(2)) < 0.012
            assert z["elapsed"] + z["leading"] + z["trailing"] == x["ticks"]
    assert rows["min_relative_error"] > 0.105
    u, v = rows["cases"][2:]
    assert u["calibrated_at_01"] + 0.05 < u["target_y"]
    assert v["calibrated_at_01"] - 0.19 > v["target_y"]
