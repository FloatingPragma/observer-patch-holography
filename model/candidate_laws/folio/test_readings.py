"""Independent finite checks for Folio's reader and its replay records."""

from copy import deepcopy
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import pytest

from model.executable_model.carrier import federation

from . import candidate, readings
from .distance import bounds


def test_delivered_visits_and_broken_receipts():
    board = federation(0)
    row = [1, 0, 1, 0, -2, 0, 0, 0, 0, 0, 0, 0]
    pages = candidate.settle(board, row * board.cells, seed=23)
    encoded = json.dumps(pages, sort_keys=True, separators=(",", ":")).encode()
    assert readings.digest(pages) == sha256(encoded).hexdigest()
    visits, route, opening = readings.visits_from_pages(board, pages)
    assert sum(len(p["sent"]) for p in pages) == sum(
        v[3] for line in visits for v in line
    )
    assert sum(len(line) for line in visits) == len(route)
    assert all(opening[i] == 0 for i in range(len(visits)) if i % 12 in (2, 10))
    assert all(i % 12 not in (2, 10) for i, _ in route[: sum(opening)])
    assert route[sum(opening)][0] % 12 in (2, 10)
    bad = deepcopy(pages)
    bad[0]["received"].pop()
    with pytest.raises(ValueError, match="copies disagree"):
        readings.visits_from_pages(board, bad)
    bad = deepcopy(pages)
    bad[0]["accounts"][0][1] += 1
    with pytest.raises(ValueError, match="Incomplete settlement"):
        readings.visits_from_pages(board, bad)
    with pytest.raises(ValueError, match="80 homes"):
        readings.compare(board, pages, 20270714)


def test_maximum_closure_against_enumeration():
    # A finite order with a shared predecessor, incomparable nodes and a join.
    requirements = [0, 0, 1, 3, 5, 15]
    subsets = [
        s
        for s in range(1 << len(requirements))
        if all(not s >> i & 1 or not r & ~s for i, r in enumerate(requirements))
    ]
    for w in product((-1, 1), repeat=len(requirements)):
        expected = max(sum(x for i, x in enumerate(w) if s >> i & 1) for s in subsets)
        assert readings._maximum(list(w), requirements) == expected


def test_registered_contrasts_and_invalid_windows():
    data = json.loads(Path(__file__).with_name("measurements.json").read_text())
    assert set(map(int, data)) == set(candidate.SEEDS)
    for seed in candidate.SEEDS:
        row = data[str(seed)]
        lo, hi = row["tick_difference_total"]
        assert lo <= hi and hi > 0
        distances = row["distance_thousandths"]
        if seed == 20270713:
            assert lo < 0
            assert distances["Y"][0][1] >= distances["Y"][1][0]
        else:
            assert lo > 0
            assert distances["Y"][0][1] < distances["Y"][1][0]
        assert distances["W"][0][1] < distances["W"][1][0]
        assert distances["unit"][0][1] >= distances["unit"][1][0]
    empty = [0] * 960
    with pytest.raises(ValueError, match="No positive weight"):
        bounds(20270714, [[] for _ in empty], [(empty, empty)] * 3)


def test_clock_reader_on_a_complete_small_sphere():
    # Regression on 20 homes. The published comparisons use 80.
    board = federation(0)
    pages = candidate.run(20270713, level=0)
    visits, route, opening = readings.visits_from_pages(board, pages)
    cuts = readings.anchor_cuts(visits, route, opening)
    assert [low[6] for low, _ in cuts] == [0, 14, 27]
    assert readings.elapsed(visits, route, cuts) == [31, 66]
    assert readings.brackets(visits, route, cuts) == {
        "remote_sends": 703,
        "same_tick": 3,
    }
    # Reordering two independent events in the traversal must preserve all
    # bounds and counts. In particular the scheduler supplies no clock.
    k = next(i for i in range(len(route) - 1) if set(route[i]).isdisjoint(route[i + 1]))
    route[k], route[k + 1] = route[k + 1], route[k]
    assert readings.anchor_cuts(visits, route, opening) == cuts
    assert readings.elapsed(visits, route, cuts) == [31, 66]
    assert readings.brackets(visits, route, cuts) == {
        "remote_sends": 703,
        "same_tick": 3,
    }
