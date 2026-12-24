"""Audit disjoint inputs, alternate contacts, failed ranks and forecasts on both kernels."""

from pathlib import Path
import json
import numpy as np
import pytest

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import turn_reader as reader, turn_trial as trial

ROOT = Path(__file__).parent
CONTROL = ROOT.parent / "hinge_corners"


@pytest.mark.parametrize("control", [False, True])
def test_both_channels(control):
    rows = trial.survey(control)
    if rows != json.loads(((CONTROL if control else ROOT) / "turn.json").read_text()):
        pytest.fail("Changed registration or response")
    assert sum(row["lanes"] for row in rows) == 1260
    assert sum(row["contrast_held"] for row in rows) == 20160
    assert sum(row["trials"] for row in rows) == 17622360
    for row in rows:
        assert row["pinned"] == 12
        assert row["registered"] == row["lanes"]
        assert row["no_turn_misses"] and row["straight_misses"]


def test_two_actual_routings():
    rows = [trial.routing(i) for i in range(3)]
    if rows != json.loads((CONTROL / "turn_routing.json").read_text()):
        pytest.fail("Changed held routing results")
    assert sum(row["equal_sums"] for row in rows) == 50400
    assert [row["joint"] for row in rows] == [[[45, 53, 0, 0]], [], []]
    assert all(
        row["straight_on_matched"] and row["matched_on_straight"] for row in rows
    )


def test_all_matches_and_separation():
    seed = 14130294
    s = Screen(0)
    book, _ = release(s, law.opening(s, seed), 40)
    sums, contra, *_ = trial.read(book, seed)
    # Changes in the common direction cancel in both combinations.
    changed = book + 1
    s1, c1, *_ = trial.read(changed, seed)
    assert np.array_equal(c1[0], contra[0]) and not np.array_equal(s1[0], sums[0])
    changed = book.copy()
    changed[:, :, 1] += 1
    changed[:, :, 2] -= 1
    s1, c1, *_ = trial.read(changed, seed)
    assert not np.array_equal(c1[0], contra[0]) and np.array_equal(s1[0], sums[0])
    rule = reader.recover(contra[0])
    x, f = reader.features(contra[0])
    for i in range(len(x)):
        answers = []
        for j in range(len(x)):
            if i // 3 == j // 3:
                continue
            for lag in reader.LAGS:
                for flip in (0, 1):
                    hit = reader.fit(x, f, (i, j, flip, lag))
                    if hit is not None:
                        answers.append((j, lag, flip))
        if answers != [(rule.mate[i], rule.lag[i], int(rule.eta[i] < 0))]:
            pytest.fail(f"Missed an alternative at {i}")


def test_rank_loss():
    s = Screen(0)
    seed = 14130297
    _, b, _ = prepared(s, law.opening(s, seed), 40, straight=True)
    data = trial.read(b, seed)[1][0]
    with pytest.raises(ValueError, match="Rank loss"):
        reader.recover(data)
    failed = []
    rule = reader.recover(data, failed)
    assert failed == [(45, 53, 0, 0)] and rule.mate[45] == 53
    with pytest.raises(ValueError, match="Rank loss"):
        reader.recover(np.zeros_like(data), [])
