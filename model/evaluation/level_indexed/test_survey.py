"""Audit the anonymous survey with and without the public Collider checkout."""

import json
import os
from pathlib import Path

import pytest

from .recover import predict, recover
from .survey import CASES, certificates, digest, forecasts, survey


def results():
    path = Path(__file__).with_name("survey.jsonl")
    return [json.loads(line) for line in path.read_text().splitlines()]


def read(blocks):
    source = iter(blocks)

    def ask(kind, pay):
        key, data = next(source)
        assert digest(pay) == key
        return data

    decoded = recover(38, ask)
    assert next(source, None) is None
    return decoded


def test_from_local_blocks_only():
    case = results()[0]
    assert digest(case["blocks"]) == case["responses"]
    first, begins, order, colors = read(case["blocks"])
    assert digest(order) == case["chart"]
    assert colors == 5
    lower, panel = certificates(order)
    assert len(panel) == 6 and digest([lower, panel]) == case["certificate"]
    for (_, ties, original, flipped), trial in zip(forecasts(order, first, begins),
                                                   case["scores"], strict=True):
        assert ties == trial["ties"]
        assert not sum(ties.values())
        assert digest(original) == trial["held"]["forecast"]
        assert digest(flipped) == trial["control"]["forecast"]


def test_missing_marker_and_false_rank():
    blocks = results()[0]["blocks"]
    late = next(i for i, (_, b) in enumerate(blocks[0][1]) if b)
    blocks[1][1][late] = None
    with pytest.raises(ValueError, match="Missing forward marker"):
        read(blocks)
    blocks = results()[0]["blocks"]
    blocks[7][1][late], blocks[8][1][late] = 1, 0
    with pytest.raises(ValueError, match="Inconsistent debit"):
        read(blocks)


def test_leaf_and_exit_premises():
    # A late payer has two collector sides. Its single working side
    # cannot be inferred by eliminating the other two working sides.
    data = iter([[[0, False], [0, True]], [None, 1], [None, 0],
                 [None, 1], [None, 1], [None, None], [1, 0], [1, 0]])
    with pytest.raises(ValueError, match="Unresolved leaf"):
        recover(2, lambda *_: next(data))
    # K3,3 has no exit. Any positive grant would circulate forever.
    closed = [[[j, i % 3] for j in (range(3) if i >= 3 else range(3, 6))] for i in range(6)]
    with pytest.raises(ValueError, match="no collector"):
        predict(closed, [0]*6, [False]*3 + [True]*3, [1]*6)


def test_size_and_controls():
    expected = [
        (38, 5, 6, 33737, 124634, 34290, 0, 0),
        (10200, 7, 120, 356138076, 2700318, 889376, 0, 0),
        (6426, 6, 246, 100000716, 1185265, 685571, 368, 605),
    ]
    for name, result, row in zip(CASES, results(), expected, strict=True):
        n, colors, readers, payments, first, second, ties1, ties2 = row
        assert (name, n, readers, colors) == tuple(result[k] for k in ("name", "active", "readers", "colors"))
        assert result["probes"] == n.bit_length()+3+3*colors
        assert result["payments"] == payments
        for trial, count, ties in zip(result["scores"], (first, second), (ties1, ties2), strict=True):
            assert trial["held"]["payments"] == trial["control"]["payments"] == count
            assert trial["held"]["forecast"] != trial["control"]["forecast"]
            assert sum(trial["ties"].values()) == ties
    assert results()[2]["scores"][0]["ties"] == dict(silent=269, leaf=77, middle=22, other=0)


@pytest.mark.skipif(not os.environ.get("OPH_LEVEL_REPLAY"), reason="Pinned level-indexed files required")
@pytest.mark.parametrize("name", CASES)
def test_survey_replay(name):
    assert survey(os.environ["OPH_LEVEL_REPLAY"], name) == results()[CASES.index(name)]
