"""Checks on withheld predictions, exact transfer constraints and clock alternatives."""
from itertools import combinations
import json
import os
from pathlib import Path

import numpy as np
import pytest

from . import clock, panel, reader, trial


def records():
    path = Path(__file__).with_name("results.jsonl")
    return [json.loads(row) for row in path.read_text().splitlines()]


@pytest.fixture(params=records(), ids=["twenty", "eighty"])
def record(request):
    return request.param


def test_identification(record):
    chart = record["chart"]
    n = len(chart)
    assert record["homes"] == n
    logs = reader.first_arrivals(chart)
    assert all(len(log) == {20: 6, 80: 12}[n] for log in logs)
    # Construct an invertible calibration and its true terminal readings by hand.
    # This tests the reader only. The published results require actual settlements.
    x = 2*np.eye(3*n, dtype=np.int64)-1
    holders = [j for row in chart for j in row]
    readings = []
    for log in logs[:n//2]:
        channels = []
        for batch in reversed(log):
            own = [i for i in range(3*n) if i//3 in batch]
            received = [i for i, peer in enumerate(holders) if peer in batch]
            channels.append([x[:, own].sum(1), x[:, received].sum(1)])
        readings.append(np.array(channels).transpose(2, 0, 1))
    found, size = reader.decode(x, readings)
    assert found == chart and size == record["listeners"]
    with pytest.raises(ValueError, match="tied"):
        reader.decode(x, readings[:size-1])
    readings[0][0, 0, 1] += 1
    with pytest.raises(ValueError):
        reader.decode(x, readings)
    with pytest.raises(ValueError, match="rank"):
        reader.left_inverse(np.column_stack((x[:, 0], x[:, 1], x[:, 1])))


def test_checks_and_minimum(record):
    chart = record["chart"]
    logs = reader.first_arrivals(chart)
    n = len(chart)
    # Count separating triples independently, using ranked arrival vectors.
    dist = [trial.distances(log) for log in logs]
    for width in (1, 2, 3):
        wins = sum(len({tuple(dist[h][i] for h in group) for i in range(n)}) == n
                   for group in combinations(range(n), width))
        assert wins == record["resolution"]["separating_panels"][width-1]
    result = record["result"]
    assert trial.comparison(*logs[-2:]) == result["comparison"]
    assert result["comparison"]["error"] == "1"
    assert result["sums"] == 6*record["reserved"]*sum(map(len, logs))
    assert result["held_back"] == 6*record["reserved"]*sum(map(len, logs[-2:]))
    assert all(k > 0 for k in result["same_bin_rival_misses"])
    counts = dict(result["lags"])
    assert counts[-1] == counts[1] > 0 and sum(counts.values()) == 3*n*n


def test_prompt(record):
    chart = record["chart"]
    diameter, bound = clock.spread_bound(chart)
    assert (diameter, bound) == {20: (3, 10), 80: (6, 19)}[len(chart)]
    # Unknown origins and unequal one-way costs need not spoil exact ties.
    launch = [i % 7 for i in range(len(chart))]
    costs = {(i, j): 8+launch[j]-launch[i] for i, row in enumerate(chart) for j in row}
    predictions = clock.prompt(chart, costs, launch)
    for h, log in enumerate(reader.first_arrivals(chart)):
        for t, batch in enumerate(log):
            assert {predictions[h][s] for s in batch} == {launch[h]+8*t}
    costs[0, chart[0][0]] += 1
    changed = clock.prompt(chart, costs, launch)
    assert changed[chart[0][0]][0] != predictions[chart[0][0]][0]


def test_barrier(record):
    chart = record["chart"]
    n = len(chart)
    assert n-2 in chart[-1]
    costs = {(i, j): 1 for i, row in enumerate(chart) for j in row}
    assert all(row == list(range(len(row))) for row in clock.barrier(chart, costs))
    costs[n-2, n-1] += 1
    changed = clock.barrier(chart, costs)
    assert changed[-1][:4] == [0, 2, 3, 5]
    assert changed[-2][:4] == [0, 1, 3, 4]


def drift(times, costs, listener, senders):
    gaps = []
    for j in senders:
        first, second = [t+costs[j, listener] for t in times[j][:2]]
        gaps.append(second-first)
    return max(gaps)-min(gaps)


def test_minimum_and_sharpness(record):
    chart = record["chart"]
    n = len(chart)
    chosen = panel.PANELS[n]
    assert len(chosen) == n//2 and len(set(panel.components(chart, chosen))) == 1
    # Every individual removal has an explicit indistinguishable timing rival.
    for h in chosen:
        rest = set(chosen)-{h}
        costs = panel.cut_witness(chart, rest)
        times = clock.barrier(chart, costs)
        assert all(drift(times, costs, i, chart[i]) == 0 for i in rest)
        assert drift(times, costs, h, chart[h]) > 0
        assert {log[1] for log in times} == {1, 2}
    diameter = panel.widths(chart, chosen)
    assert diameter == {20: 5, 80: 13}[n]
    # Distance from a diameter endpoint attains the error bound.
    links = [set() for _ in chart]
    for h in chosen:
        for i, j in combinations(chart[h], 2):
            links[i].add(j)
            links[j].add(i)
    longest = max(reader.first_arrivals(links), key=len)
    d = trial.distances(longest)
    costs = {(i, j): 1+d[j] for i, row in enumerate(chart) for j in row}
    times = clock.barrier(chart, costs)
    assert max(drift(times, costs, i, chart[i]) for i in chosen) == 1
    increments = np.diff(times, axis=1)
    assert np.ptp(increments) == diameter


@pytest.mark.skipif(not os.environ.get("OPH_REPLAY_KERNEL"), reason="Pinned Collider required")
def test_full_replay(record):
    level = {20: 0, 80: 1}[record["homes"]]
    result = trial.trial(Path(os.environ["OPH_REPLAY_KERNEL"]), level)
    # Normalize tuples to match the JSON representation.
    assert json.loads(json.dumps(result)) == record
