"""Controls for late signals and the receipt."""

from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_28.reachable.boundary import read


def test_replay():
    saved = json.loads(Path(__file__).with_name("record.json").read_text())
    assert read.result() == saved
    for r in saved["private"]:
        assert r["signatures_through_order"][-1] == r["faces"]
    assert Q(saved["exact"]["uniform_peak_squared_floor"]) > Q(264, 10**16) ** 2


@pytest.mark.parametrize("w", [Q(2), Q(11, 6)])
def test_changed_remote_weight_and_delay(w):
    # Dual triangle, one launch per comparison. Recheck by actual signed steps.
    cols = [{0: 1, 1: 1}, {1: -1, 2: 1}, {2: -1, 0: -1}]
    areas = [Q(1), w, Q(5, 6)]

    def trace(launch):
        return [row[0] for row in read.loop.readbacks(cols, areas, launch, [0], 70)]

    echo = trace({0: 1})[:5]
    t = read.calibrate(echo, 2)
    for start, other in [(0, 0), (21, 43), (60, 3)]:
        plus = trace({0: 1, 1: 1})
        minus = trace({0: 1, 1: -1})
        assert (
            read.quadratic(t, minus[other : other + 4])
            - read.quadratic(t, plus[start : start + 4])
        ) / 4 == w / sum(areas)
    assert not any(trace({0: 1, 1: 1, 2: 1}))
    echo[-1] += Q(1, 10**10)
    with pytest.raises(AssertionError):
        read.calibrate(echo, 2)


def test_single_seam_against_direct_registered_steps():
    # Independently compare all calibration terms with the B-then-E update.
    c = read.charts(1)
    e = c.seams.index((0, 3))
    E = [Q(int(i == e)) for i in range(len(c.seams))]
    B = [Q(0)] * c.faces
    record = []
    for _ in range(2 * c.faces):
        record.append(read.mod(E[e]))
        for j, col in enumerate(c.curl):
            B[j] -= read.loop.dot(col, E) / (3 * c.areas[j])
        for j, col in enumerate(c.curl):
            for i, s in col.items():
                E[i] += s * B[j] / 3
    assert read.digest(np.array(record)) == read.private(1)["calibration_mod_sha256"]
