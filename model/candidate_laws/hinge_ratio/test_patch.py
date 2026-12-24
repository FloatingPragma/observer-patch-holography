"""Bounds against exact releases, calibrated pulse separation and withheld lanes."""

import json
from pathlib import Path
import numpy as np
import pytest
from flint import fmpq as Q
from ..hinge import law
from ..hinge.screen import Screen
from . import approach, patch_trial, patch_read, phase_trial, enclosure


def number(text):
    return Q(*map(int, text.split("/")))


@pytest.mark.parametrize("control", [False, True])
def test_replay_patch(control):
    here = Path(__file__).parent
    if control:
        here = here.parent / "hinge_pairs"
    ref = json.loads((here / "patch.json").read_text())
    assert [row["seed"] for row in ref] == list(range(14130327, 14130332))
    for row in ref:
        # Include the exact Level 2 check and one reserved calibration on every build.
        if row["level"] == 2 or row["turn"] == 1:
            if patch_trial.experiment(row["level"], control, row["turn"]) != row:
                pytest.fail("Changed pulse comparison")
        assert row["control"] == control
        d = len(row["path"]) - 1
        assert row["matches"] == [[d, row["lane"]]]
        assert number(row["separation"]) > 0
        measured = number(row["pulse"])
        expected = number(row["predicted"])
        assert abs(measured - expected) <= number(row["error"]) + number(
            row["uncertainty"]
        )
        if control:
            assert abs(expected) == 4 * Q(2, 5) ** (d - 1)
        assert row["detector"]["first"] is not None


def test_enclosure_at_low_precision():
    s = Screen(0)
    opening = law.opening(s, 14130332)
    op, _, _ = law.settle(s, opening)
    exact, ignored = phase_trial.execute(s, op, 5, 0, False)
    for bits in (8, 16, 32):
        data, _, error = enclosure.release(s, op, 5, bits)
        assert np.any(exact != data)
        for t, (x, y) in enumerate(zip(exact, data, strict=True), 1):
            bound = enclosure.radius(s.n_homes, t, 1 << bits)
            assert sum(v * v for v in (x - y).flat) <= bound * bound
            assert bound <= error
    with pytest.raises(ValueError):
        enclosure.release(s, opening, 1)


def test_ties():
    x = [Q(1), Q(-1)]
    assert patch_read.fits(x, x, Q(0))
    assert not patch_read.fits([-v for v in x], x, Q(0))
    assert not patch_read.fits(x, [Q(0), Q(1)], Q(1, 2))
    assert patch_read.fits([Q(0), Q(0)], x, Q(1))
    with pytest.raises(ValueError):
        patch_read.calibrate(np.full((2, 3), Q(1)), Q(5), 4)
    words = np.full((4, 3), Q(2))
    assert len(patch_read.decode(words, words[0], Q(0))) == 6


@pytest.mark.parametrize("control", [False, True])
def test_every_approach(control):
    here = Path(__file__).parent
    if control:
        here = here.parent / "hinge_pairs"
    report = approach.experiment(control)
    if report != json.loads((here / "approach.json").read_text()):
        pytest.fail("Changed six-path comparison")
    trials = report["trials"]
    assert sorted(t["lane"] for t in trials) == [0, 0, 1, 1, 2, 2]
    for t in trials:
        lane = t["lane"]
        positions = [3, 5, 6, 7, 8, 9] if lane == 1 else [6]
        assert t["fits"] == [[n, lane] for n in positions]
        assert t["absolute"] == [[6, lane]]
        assert t["agreed"] == [6]
        assert t["separate"] == [
            ([6] if i != lane or control else []) for i in range(3)
        ]
        assert abs(number(t["pulse"]) - number(t["predicted"])) <= number(
            report["error"]
        ) + number(t["bound"])
