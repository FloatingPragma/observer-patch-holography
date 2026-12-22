"""Check the order certificate separately from physical response controls."""

from itertools import product
import json
import numpy as np
import pytest
from . import chart, cone_read, cone_runs as C, signal_mean as M, signal_read


def test_finite_chart():
    result = chart.report()
    saved = json.loads((C.HERE / "chart.json").read_bytes())
    assert result["histories"] == saved["histories"]
    assert len(result["histories"]) == 32
    for key, total in (("windows", 63), ("pairs", 303800), ("comparable", 217020)):
        assert sum(row[key] for row in result["histories"]) == total
    assert result["panel"]["margin"] > 0.037
    assert result["panel"]["comparable"] == 1940
    # Independently enumerate all first and last events against the
    # chart for the order, using contact paths of length at most two.
    adj = chart.parents(C.originals()[M.SEED][0])
    two = adj + adj @ adj > 0
    assert len(result["quads"]) == 20
    for omit, quad in result["quads"].items():
        seen = {tuple(row) for row in np.delete(two[:, quad], int(omit), axis=0)}
        assert (
            set(product((True, False), repeat=4)) - {(False,) * 4, (True,) * 4} <= seen
        )
    # A shorter step misses some adjacent imports. A slightly longer
    # one leaves the order unchanged.
    for step in (0.70, 0.78):
        relation = chart.flat(chart.frame(adj), step)[0]
        if step == 0.70:
            assert not np.array_equal(relation, chart.dependency(adj, 5))
        else:
            assert np.array_equal(relation, chart.dependency(adj, 5))


def test_read_controls():
    trial = cone_read.report("draw")
    assert trial == json.loads((C.HERE / "draw_read.json").read_text())
    assert trial["total"] == trial["reachable"] == 47
    assert trial["response"] == 16 and trial["word_beyond"] == 5
    actual = cone_read.report("axis")
    assert actual == json.loads((C.HERE / "axis_read.json").read_text())
    assert actual["total"] == actual["reachable"] == actual["word_beyond"] == 5
    origin = next(
        r for r in actual["pairs"] if (r["seed"], r["site"]) == (M.SEED, M.SITE)
    )
    far = next(z for z in origin["changed"] if z["home"] == 11)
    assert far["lag"] == 5 and not far["visit"]
    assert far["plus"][1] == [40, 40, 40] and far["minus"][1] == [40, 28, 10]


def test_independent_fresh_offers():
    data = signal_read.report()
    saved = json.loads((C.HERE / "signal_read.json").read_text())
    assert data["pairs"] == 192 and data["receipt"] == saved["receipt"]
    for r, s, delta in zip(
        data["results"], saved["results"], [3 / 8, 51 / 1024], strict=True
    ):
        assert r["histogram"] == s["histogram"]
        assert r["predicted"] == delta and r["agrees"]
        assert r["difference"] > 3 * r["se"]
        assert r["difference"] == pytest.approx(s["difference"])


def test_unmatched_chart_fails():
    adj = chart.parents(C.originals()[M.SEED][0])
    adj[:] = 0
    with pytest.raises(ValueError, match="antipode"):
        chart.lags(adj)
