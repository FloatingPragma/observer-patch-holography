"""Pinned route receipts and independent sensitivity controls for the clock test."""

from collections import Counter
from hashlib import sha256
import json

import numpy as np

from . import audit_timing, surveys, timing

COUNTS = {
    "717002": [(76, 70, 6), (0, 0, 0), (1401, 1112, 75), (3, 3, 0)],
    "818010": [(52, 44, 4), (1, 1, 0), (3602, 1752, 350), (24, 21, 11)],
    "919006": [(53, 44, 15), (0, 0, 0), (1648, 1186, 226), (1, 1, 1)],
    "1020040": [(83, 73, 14), (0, 0, 0), (489, 422, 103), (0, 0, 0)],
}


def report():
    return json.loads((timing.HERE / "timing.json").read_bytes())


def test_receipts():
    data = report()
    assert (
        data["plan"] == sha256((timing.HERE / "CLOCK_PLAN.md").read_bytes()).hexdigest()
    )
    assert data["stations"] == [0, 654, 572, 1204, 1019]
    assert set(data["histories"]) == set(COUNTS)
    for key, path in surveys.ARCHIVES:
        seed = key.split("-")[1].split("/")[0]
        row = data["histories"][seed]
        assert (
            row["manifest"] == sha256((path / "manifest.json").read_bytes()).hexdigest()
        )
        assert len(bytes.fromhex(row["table"])) == 32
        for j, (trial, counts) in enumerate(
            zip(row["trials"], COUNTS[seed], strict=True)
        ):
            assert trial["directed"] == (j < 2) and trial["slack"] == j % 2
            assert trial["total"] == 400 * 5 * 4 * 3
            assert (trial["violations"], trial["starts"], trial["home_zero"]) == counts
            w = trial["witness"]
            if not counts[0]:
                assert w is None
                continue
            hits, misses = w["hits"], w["misses"]
            assert hits[0] == misses[0]
            assert hits[0][0] == hits[-1][0] == misses[-1][0]
            assert hits[-1][1] <= misses[-1][1]
            assert len(hits) == len(misses) == (5 if j < 2 else 4)
            if counts[2]:
                assert hits[0][0] == 0

            def legs(path):
                nodes = [h for h, t in path]
                assert len(set(nodes)) == 3
                assert set(nodes).issubset(data["stations"])
                assert all(1 <= t <= 500 for h, t in path)
                return Counter(
                    (u, v) if trial["directed"] else tuple(sorted((u, v)))
                    for u, v in zip(nodes[:-1], nodes[1:], strict=True)
                )

            assert legs(hits) == legs(misses)


def test_lean_labels():
    trials = report()["histories"]["818010"]["trials"]
    # Match the label and edge hypotheses of the concrete Lean statements.
    assert report()["histories"]["919006"]["trials"][2]["witness"] == dict(
        hits=[[0, 6], [654, 17], [572, 25], [0, 32]],
        misses=[[0, 6], [572, 13], [654, 21], [0, 33]],
    )
    assert trials[0]["witness"] == dict(
        hits=[[0, 48], [654, 60], [0, 73], [572, 80], [0, 86]],
        misses=[[0, 48], [572, 55], [0, 62], [654, 74], [0, 86]],
    )
    assert trials[1]["witness"] == dict(
        hits=[[1019, 2], [572, 14], [1019, 24], [0, 31], [1019, 39]],
        misses=[[1019, 2], [0, 8], [1019, 15], [572, 27], [1019, 39]],
    )


def artificial(delays):
    # Algebraic clocks with unequal, irregular increments. Never simulation data.
    m = np.arange(1, 501)
    clock = np.array([20 * m + 3 * ((j * m + 1) % 4) + 2 * j for j in range(5)])
    assert np.all(np.diff(clock, axis=1) > 0)
    return np.stack(
        [
            np.column_stack(
                [
                    1 + np.searchsorted(target, source + delays[i, j])
                    for j, target in enumerate(clock)
                ]
            )
            for i, source in enumerate(clock)
        ],
        axis=1,
    )


def test_clock_controls():
    delays = 90 + 15 * np.abs(np.arange(5)[:, None] - np.arange(5))
    np.fill_diagonal(delays, 0)
    equal = artificial(delays)
    for directed in (True, False):
        for slack in (0, 1):
            r = timing.compare(equal, directed, slack)
            audit_timing.recompute(equal, r)
            assert r["total"] == 24000 and r["violations"] == 0
    # One direction becomes slower. A *fixed directed* travel time still fits.
    delays[0, 1] += 150
    asymmetric = artificial(delays)
    directed = timing.compare(asymmetric, True, 0)
    paired = timing.compare(asymmetric, False, 0)
    for row in (directed, paired):
        audit_timing.recompute(asymmetric, row)
    assert directed["violations"] == 0 < paired["violations"]


def test_slack_and_censoring():
    # Write 31's first direction is delayed by four receiver labels.
    n = np.arange(1, 501)
    table = np.full((500, 5, 5), 501, dtype=int)
    for i, j in ((0, 1), (1, 0), (0, 2), (2, 0)):
        table[:, i, j] = np.minimum(n + 7, 501)
    table[30:35, 0, 1] = 42
    results = [timing.compare(table, True, s) for s in (0, 1)]
    for row in results:
        audit_timing.recompute(table, row)
        assert row["total"] == 800
    assert results[0]["violations"] > 0 == results[1]["violations"]
