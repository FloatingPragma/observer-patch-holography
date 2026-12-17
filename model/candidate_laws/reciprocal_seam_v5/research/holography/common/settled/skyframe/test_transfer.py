import json
from math import exp, pi

import numpy as np
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.skyframe import (
    transfer as t,
)


def test_route():
    word = t.s.ROUTE
    labels = list(range(6))
    for a, b in zip(word[::2], word[1::2], strict=True):
        assert a == b
        labels[a], labels[a + 1] = labels[a + 1], labels[a]
    assert labels == [2, 3, 4, 5, 0, 1]
    for g in t.s.pulses():
        phase = g.sum(axis=1)[0]
        u = g / phase
        assert np.max(abs(u.sum(axis=0) - 1)) < 1e-12
        assert np.max(abs(np.linalg.matrix_power(u, 4) - t.s.ROOT)) < 1e-12


def test_phases():
    got = t.run()
    saved = json.loads((t.f.HERE / "transfer.json").read_text())
    assert got["reference_DBAC"] == saved["reference_DBAC"]
    assert got["records"] == saved["records"]
    base, padded, short, marked = got["records"]
    assert [x["max_angular_change"] for x in (base, padded, short, marked)] == [
        0,
        0,
        0.5,
        0,
    ]
    assert base["pilots"][1]["probabilities"][1] == [1, 0, 0]
    assert marked["pilots"][1]["probabilities"][1] == [0.5, 0.5, 0]
    assert abs(got["phase_control"]["X_conditioned"] - 0.6) < 0.005
    assert got["small_time_upper"] < 0.0032
    assert abs(exp(2 * pi * got["predicted_modular_time"]) - 7) < 1e-12
    for gap in got["phase_targets"]:
        assert gap["modular_X"] > 0.4
