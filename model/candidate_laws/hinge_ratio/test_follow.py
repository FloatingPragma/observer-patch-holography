"""Reproduce the exact calibration, the initial tie and both novel held readings."""

from pathlib import Path
from random import Random
import json
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from . import after, blind, enclosure, follow, patch, phase_trial, stream
from .agreement import switched


def test_transfer():
    here = Path(__file__).parent
    report = json.loads((here / "follow.json").read_text())
    screen = Screen(3)
    expected, calibration = follow.templates(screen, 2)
    assert calibration == report["calibration"]
    extended = after.extend(blind.catalogue(screen, 63, 2), screen, 63, 2)
    pilot, sha = phase_trial.execute(screen, law.opening(screen, 14130337), 1, 0, False)
    assert sha == report["pilot"]
    base, _ = patch.prepare(screen, pilot[0], 63, 10, turn=2)
    assert report["trials"][0]["events"] == [None]
    assert len(report["trials"]) == 127
    assert {row["source"] for row in report["trials"][1:]} == {
        h for t, l, h in extended if l == "ratio"
    }
    rng = Random(14130337 + 900)
    for row in report["trials"]:
        gains = [Q(rng.randrange(100, 201), 100) for _ in range(7)]
        h = row["source"]
        assert row["wide"] == 0
        if h == -1:
            continue
        d = row["distance"]
        desired = [[d, "ratio", h]]
        event = row["events"][0]
        assert event["offset"] + 3 == d
        assert row["refined"] == desired
        if h not in expected:
            assert event["matches"] == desired
            continue
        assert len(event["matches"]) == 2
        data, digest, err = enclosure.release(screen, switched(screen, base, [h]), 9)
        assert digest == row["sha256"]
        x = data[:, 63, 0]
        assert np.all(abs(x[4] - expected[h]) <= err)
        readings = [
            stream.quantize(a, g, err) for a, g in zip(x[2:], gains, strict=True)
        ]
        events = stream.detect(extended, x[:2], readings)
        assert events == row["events"]
        assert follow.follow(events, readings[:2], expected) == event["matches"]
        assert follow.follow(events, readings, expected) == desired
        # A sign reversal is outside the positive gain uncertainty.
        foreign = readings.copy()
        foreign[2] = [[-a for a in b] for b in readings[2]]
        assert follow.follow(events, foreign, expected) != desired
