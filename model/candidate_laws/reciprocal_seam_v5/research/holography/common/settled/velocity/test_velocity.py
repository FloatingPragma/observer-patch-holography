import json
from itertools import pairwise
from pathlib import Path

import numpy as np
import pytest

from . import velocity as v

HERE = Path(__file__).resolve().parent


@pytest.fixture(scope="module")
def reading():
    return v.read(4, replicas=20)


def test_receipt_matches(reading):
    stored = json.loads((HERE / "readings.json").read_text())["reading"]
    for key in ("line", "rows", "held_prediction", "cone_homes_per_count"):
        assert reading[key] == stored[key]
    assert reading["velocity_of_mean"]["P_homes_per_count"][0] == pytest.approx(
        stored["velocity_of_mean"]["P_homes_per_count"][0], abs=1e-9
    )


def test_two_panels_agree_on_their_own_clocks(reading):
    held = reading["held_prediction"]
    assert 0.9 < held["chi2_per_cell"] < 1.1 and held["max_abs_z"] < 5
    speed = reading["velocity_of_mean"]
    assert speed["Q_over_P"] == pytest.approx(speed["tick_ratio"], rel=1e-3)
    p, sd = speed["P_homes_per_count"]
    assert abs(p - speed["exact_homes_per_count"]) < 4 * sd


def test_journal_ruler_is_the_line_index():
    g, _ = v.sphere(3)
    path = v.longest_line(g)
    dist = v.nx.single_source_shortest_path_length(g, path[0])
    assert [dist[h] for h in path] == list(range(len(path)))


def test_cone_bounds_every_placement():
    g, rank = v.sphere(3)
    path = v.longest_line(g)
    rel = v.Release([rank[frozenset(e)] for e in pairwise(path)])
    p = rel.placements(120)
    cone = rel.cone(120)
    for c in range(121):
        assert np.all(p[c, cone[c] + 1:] < 1e-28)


def test_regular_order_moves_at_half_the_cone():
    assert v.ratio([k % 2 for k in range(199)])["ratio"] == pytest.approx(0.5, abs=1e-3)


def test_charge_holds_and_records_slow():
    g, rank = v.sphere(3)
    path = v.longest_line(g)
    ranks = [rank[frozenset(e)] for e in pairwise(path)]
    rel = v.Release(ranks)
    x = np.arange(rel.n)
    free = rel.placements(100)[100] @ x
    held = v.Release(ranks, v.DOWN).placements(100)[100] @ x
    seen = v.monitored(rel, 100)[100] @ x
    assert held < 3 < seen < free / 2
