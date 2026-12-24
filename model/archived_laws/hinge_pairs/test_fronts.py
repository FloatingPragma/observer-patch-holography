"""Reproduce the two arrival tests and challenge the angular inference."""

import json
from pathlib import Path
import numpy as np
import pytest
from . import front_trial, front_reader

ROOT = Path(__file__).parent


def records(control):
    folder = ROOT.parent / "hinge_corners" if control else ROOT
    return json.loads((folder / "fronts.json").read_text())


@pytest.mark.parametrize("level", [1, 2, 3])
@pytest.mark.parametrize("control", [False, True])
def test_preparations(level, control):
    row = front_trial.run(level, control)
    if row != records(control)[level - 1]:
        pytest.fail(f"Changed front on level {level} control {control}")
    n = 2**level
    assert row["distances"] == [0, 2 * n - 2, 4 * n - 3, 6 * n - 3]
    assert row["sum_misses"] == 0
    assert row["paths"]["full"] == dict(
        misses=0, later=row["graph_misses"], unresolved=0, checked=3960, wrong=0
    )
    assert row["paths"]["unsigned"]["misses"] == row["graph_misses"]
    assert row["paths"]["fixed_launch"]["misses"] == 0
    if not control:
        assert row["paths"]["fixed_rate"]["misses"] == (56, 70, 72)[level - 1]
    relaxed = row["relaxed"]
    assert relaxed["held"] == 99
    assert relaxed["beyond_one"] == relaxed["graph_class_misses"] == 0
    if level < 3:
        assert relaxed["late"] == dict(invariant=False, scalar=False)
    if control or level == 3:
        assert row["misses"] == 0 and row["held"] == 99
    else:
        assert "failure" in row["chart"]
    err = relaxed["errors"]
    assert 0 < err["arc"] < 1 and (err["chord"] > 1) == (level >= 2)


def test_two_senders_leave_a_held_tie():
    for row in records(True):
        reports = np.array(row["counts"])
        used = []

        def ask(i):
            used.append(i)
            if len(used) > 3:
                pytest.fail("Used held report")
            return reports[i].copy()

        predicted, info = front_reader.forecast(ask)
        assert info["anchors"] == used == row["senders"]
        assert np.array_equal(predicted, reports)
        i, j = used[:2]
        labels = np.arange(len(reports))
        k = used[2]
        pair = np.flatnonzero(
            (reports[i] == reports[i, k]) & (reports[j] == reports[j, k])
        )
        assert len(pair) == 2
        labels[pair] = pair[::-1]
        other = reports[labels][:, labels]
        assert np.array_equal(reports[[i, j]], other[[i, j]])
        assert not np.array_equal(reports, other)


def test_effect_of_scrambling_or_corrupting_counts():
    times = np.array(records(True)[1]["counts"])
    labels = np.arange(11, -1, -1)
    reordered = times[labels][:, labels]
    assert np.array_equal(front_reader.forecast(reordered.__getitem__)[0], reordered)
    times[0, 1] = 100
    for use_tolerance in (True, False):
        with pytest.raises(ValueError):
            front_reader.forecast(times.__getitem__, use_tolerance)


def test_spectral_criterion_discriminates():
    row = records(True)[0]
    counts = np.array(row["counts"])
    a, b, c = row["chart"]["bins"]
    signals = (counts == a).astype(int)
    assert front_reader.channel_test(counts, [a, b, c], signals) == dict(
        invariant=True, scalar=True
    )
    signals[0] *= 2
    assert not front_reader.channel_test(counts, [a, b, c], signals)["invariant"]
