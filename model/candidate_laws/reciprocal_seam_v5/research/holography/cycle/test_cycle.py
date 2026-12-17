"""Independent checks for the receipt inverse, facet bounds, and calibrated patch."""

import json
import os
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pytest

from . import chart, cover, panel


def read(name):
    return json.loads((chart.HERE / (name + ".json")).read_text())


def test_inverse_and_margin():
    pts = np.array(
        [
            (a, b, c, c - k)
            for a, b, c, k in product(
                range(-16, 17), range(-2, 3), range(-4, 5), range(-5, 3)
            )
        ],
        dtype=int,
    ).T
    for name, direction in (("archive", chart.DIRECTION), ("robust", chart.ROBUST)):
        p = chart.position(pts, direction)
        assert np.array_equal(chart.recover(p, direction), pts)
        receipt = read(name)
        assert sum(receipt["gap_counts"].values()) == receipt["origins"] == 152773440
        assert receipt["ranges_verified"] == 7 * receipt["origins"]
        assert (
            receipt["manifest"] == chart.stream.PIN
            and receipt["joined"] == chart.assess.HASH
        )
        for row, x, q in receipt["local"]:
            assert chart.position(x, direction).tolist() == q
            lift = chart.recover(q, direction)
            assert lift.tolist() == x
            assert (
                np.max(np.abs(chart.glue.ORIGINS - lift), axis=1).tolist()
                == row["versions"]
            )
    with pytest.raises(ValueError):
        chart.recover([0, 1, 0], chart.ROBUST)
    assert chart.position((1, 0, 1, 0), chart.ROBUST).tolist() == [-1, -3, 4]
    assert np.array_equal(
        chart.position((0, 0, 0, 6), chart.ROBUST),
        chart.position((13, 0, 12, 10), chart.ROBUST),
    )


def test_cover():
    got = cover.certify()
    assert got == read("cover")
    assert [z["cells_left"] for z in got["sweep"]] == [3, 10, 33, 48, 73, 91, 76, 60, 0]
    targets = [(row["a"], c, d) for row in got["sweep"] for c, d in row["targets"]]
    # Boundary and interior samples, including the sharp direction 12/13,4/13.
    for u, v in product(range(40), repeat=2):
        if u + v >= 39:
            assert (
                min(
                    max(
                        abs(a * u - 39 * c),
                        abs(a * v - 39 * d),
                        abs(a * (u + v) - 39 * (c + d)),
                    )
                    for a, c, d in targets
                )
                <= 12
            )


def test_minimal_comparisons():
    got = panel.compare()
    assert got == read("panel")
    assert len(got["atomic"]) == 16 and len(got["maximal"]) == 13
    assert len(got["linear_misses_with_lengths_in_26ths"]) == 73
    assert got["pilot_verified"] == 52 and got["min_pilot_magnitude"] > 0.0607
    assert got["panel_returns"] == 678 and got["directed_minima"] == 210
    assert got["swaps_per_chart"] == [9] * 16
    assert got["determined_other_pairs"] == 76


def test_plot_and_ambiguity():
    survey, _, points, _ = panel.load()
    sites = survey["sites"]
    # The same 105 distances are compatible with every one of the 16 plots.
    tables = survey["integer_charts"]
    assert len({tuple(t[sites.index(1106)]) for t in tables}) == 2
    assert len({tuple(t[sites.index(785)]) for t in tables}) == 1
    for xyz in tables:
        table = panel.swap_table(list(points.values()), xyz)
        for a, b in combinations(range(len(sites)), 2):
            assert panel.distance(xyz[a], xyz[b]) == survey["distance"][a][b]
        for x in chart.glue.ORIGINS:
            q = chart.position(x, chart.ROBUST)
            assert np.array_equal(panel.patch(table, panel.patch(table, q)), q)


@pytest.mark.skipif("OPH_STAGED_202" not in os.environ, reason="full v5 overlap")
def test_mounted():
    assert chart.scan(Path(os.environ["OPH_STAGED_202"]), chart.ROBUST) == read(
        "robust"
    )
