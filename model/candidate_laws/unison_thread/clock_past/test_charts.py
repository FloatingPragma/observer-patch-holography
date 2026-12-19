"""Replay the source search, test mask integrity and independently score the charts."""

import json

import numpy as np
import pytest

from . import centre, dimension, extend, order
from .pack import HERE


def saved(name):
    return json.loads((HERE / f"{name}.json").read_bytes())


@pytest.fixture(scope="module")
def wide():
    info, packet, _ = order.packet()
    points, rel, pf = centre.constraints(info, packet, "wide")
    claim = saved("holdout")
    assert points == [tuple(row) for row in claim["events"]]
    np.testing.assert_array_equal(pf, claim["bounds"])
    return claim["solution"], rel, pf


def test_search_and_certificate(wide):
    # Presence of a reading matters. Its sign must not set the geometry.
    info, packet, _ = order.packet()
    chart, points, search = dimension.subset(info, dict(packet, sign=-packet["sign"]))
    claim = saved("dimension")
    assert search == claim["search"]
    assert points == [(t, h) for t, h, _ in claim["events"]]
    rel = dimension.causal(points, chart)
    np.testing.assert_array_equal(rel, wide[1][: len(points), : len(points)])
    dimension.validate(rel)
    assert [np.flatnonzero(row).tolist() for row in rel] == claim["future"]
    coords = claim["chart"]["tx_yz"]
    assert dimension.verify(coords, rel) == claim["chart"]["min_squared_margin"]
    # Mirroring time leaves the patterns unchanged but reverses directions.
    dimension.validate(rel.T)
    with pytest.raises(ValueError, match="bad interval"):
        dimension.verify(coords, rel.T)
    bad = rel.copy()
    bad[0, dimension.N] ^= True
    with pytest.raises(AssertionError):
        dimension.validate(bad)


def test_masked_cost_and_gradient(wide):
    claim, rel, pf = wide
    x = np.array(claim["coordinates"], dtype=float).ravel() / centre.GRID
    margin = claim["margin"]
    # Erase every reserved relation. No change in cost or derivatives
    # is allowed on or away from the saved fit.
    other = rel.copy()
    other[5:37, 37:] = False
    other[37:, 5:37] = False
    assert not np.array_equal(other, rel)
    masked = centre.energy(rel, pf, margin, hide=True)
    altered = centre.energy(other, pf, margin, hide=True)
    for point in (x, x + np.random.default_rng(20).normal(size=len(x))):
        cost, grad = masked(point)
        cost2, grad2 = altered(point)
        assert cost == cost2
        np.testing.assert_array_equal(grad, grad2)
    assert (
        centre.energy(rel, pf, margin)(x)[0] != centre.energy(other, pf, margin)(x)[0]
    )


def direct_score(coords, rel, pf):
    """Test each extra arrow by its full set of implied training pairs.

    Integer bitsets include the centre. A directed edge i→j requires
    every predecessor of i to reach every successor of j. The edge is
    impossible if any such arrow contradicts a known pair or a diagonal.
    """
    n = len(rel)
    total = n + centre.SIZE
    all_bits = (1 << total) - 1
    tests = ((1 << 37) - 1) ^ ((1 << 5) - 1)
    added = ((1 << n) - 1) ^ ((1 << 37) - 1)
    blocked, reach = [], []
    for i in range(total):
        if i < n:
            hidden = tests if i >= 37 else added if i >= 5 else 0
            edges = sum(1 << j for j, hit in enumerate(rel[i]) if hit) & ~hidden
            start = n + int(pf[i, 1]) - 1
        else:
            hidden = 0
            edges = sum(1 << j for j, last in enumerate(pf[:, 0]) if i - n + 1 <= last)
            start = i + 1
        edges |= all_bits ^ ((1 << start) - 1)
        blocked.append(all_bits ^ (edges | hidden))
        reach.append(edges)
    for mid, bit in enumerate(1 << k for k in range(total)):
        for i in range(total):
            if reach[i] & bit:
                reach[i] |= reach[mid]
    # Pre-union all prohibitions that an arrow from i inherits.
    inherited = blocked[:n]
    for i in range(n):
        for j, successors in enumerate(reach):
            if successors & (1 << i):
                inherited[i] |= blocked[j]

    def possible(i, j):
        return not (inherited[i] & (reach[j] | (1 << j)))

    out = {key: np.zeros((3, 3), int) for key in ("fixed", "open")}
    for i in range(37, n):
        for j in range(5, 37):
            forced = (reach[i] >> j | reach[j] >> i) & 1
            free = not forced and (possible(i, j) or possible(j, i))
            t, x, y, z = (u - v for u, v in zip(coords[j], coords[i], strict=True))
            predicted = (1 if t > 0 else 2) if t * t > x * x + y * y + z * z else 0
            truth = 1 if rel[i, j] else 2 if rel[j, i] else 0
            out["open" if free else "fixed"][truth, predicted] += 1
    return {k: v.tolist() for k, v in out.items()}


def test_replay_and_distinct_predictions(wide):
    claim, rel, pf = wide
    x = claim["coordinates"]
    stats = extend.evaluate(x, rel, pf)
    assert stats == claim["prediction"] == direct_score(x, rel, pf)
    assert sum(np.sum(v) for v in stats.values()) == (len(rel) - 37) * 32
    # This second chart used the reserved comparisons during fitting.
    # It satisfies the same visible pairs, yet changes open predictions.
    fitted = saved("wide")["solution"]["coordinates"]
    full = extend.evaluate(fitted, rel, pf)
    assert full["fixed"] == stats["fixed"]
    assert full["open"] != stats["open"]
    np.testing.assert_array_equal(
        np.sum(full["open"], axis=1), np.sum(stats["open"], axis=1)
    )
    assert np.trace(full["open"]) == np.sum(full["open"])


def test_reject_damaged_training_and_center(wide):
    claim, rel, pf = wide
    x = claim["coordinates"]
    broken = rel.copy()
    broken[0, 1] = True  # two distinct closes on the source label
    with pytest.raises(ValueError, match="missed a training relation"):
        extend.evaluate(x, broken, pf)
    # A joint time translation preserves all remote intervals but
    # conflicts with the actual 397 clock, which has not been translated.
    shifted = [[t + centre.GRID, *xyz] for t, *xyz in x]
    with pytest.raises(ValueError, match="central mismatch"):
        extend.evaluate(shifted, rel, pf)
