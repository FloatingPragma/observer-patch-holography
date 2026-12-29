"""Intervention tests for level-indexed repair on unmodified and funded copies."""

import gzip
import json
from pathlib import Path
from runpy import run_path

import pytest


HERE = Path(__file__).parent / "experiments/collective_current/two_remaining"
study = run_path(str(HERE / "read_short.py"))


def test_forecast_and_release():
    panels, trials = study["audit"]()
    for level, n, delayed in [(1, 23524, 2), (2, 28624, 7), (202, 29378, 9)]:
        assert panels[level, "bytes"] == n
        assert panels[level, "initially_stored"] == delayed
    for new, n, delay, moved, returns in [(False, 33, 18, 18, 1), (True, 32, 19, 16, 3)]:
        assert trials[new, "cases"] == n
        assert trials[new, "delayed"] == delay
        assert trials[new, "moved"] == moved
        assert trials[new, "back"] == returns
    assert trials[True, "miss"] == 1


def test_downstream_confirmation_matters():
    case = json.loads(gzip.decompress((HERE / "star.json.gz").read_bytes()))["202/7497"]
    assert study["check_exit"](case) == (47, 3, 7, 18)
    # Keep every report at the centre, but remove the last independent receipt.
    case["frames"][1][-1]["18"] = case["frames"][0][-1]["18"]
    with pytest.raises(AssertionError):
        study["check_exit"](case)


def test_input_size_ties():
    burst = run_path(str(HERE / "burst.py"))
    assert burst["audit"]() == dict(tied=62, earlier=3, more=1, later=66)
    case = json.loads(gzip.decompress(burst["FILE"].read_bytes()))["202/7490"]
    one, two, *others = burst["measure"](case)
    assert one == [57, [[5, 14]]]
    assert two == [57, [[5, 14], [7, 18]]]
    assert all(r == two for r in others)


def test_remote_readers():
    outside = run_path(str(HERE / "outside.py"))
    totals = outside["audit"]()
    assert totals["central"] == 462 and totals["control"] == 132
    # An unbooked grant to a reporter invalidates its inference. Three
    # extra issues complete a turn, adding one on the interior side.
    panel = {1: ([0], [3])}
    _, paid = outside["read"](1, panel, {"1": (6, 3, 0)})
    assert paid["1"] == 3 and sum(i % 3 == 0 for i in range(12)) == 4
