"""Recheck central charts using reciprocal queues and exact integer intervals."""

import json
import numpy as np
import pytest

from . import signed
from ..radial.queue_check import advance


def past(lab, events):
    # Each address records the last label on a particular line in its past.
    # A close itself is included in the past here.
    lines = sorted({h for _, h in events})
    reach = {}
    for x, y in zip(lines[::2], lines[1::2] + [0]):
        a = [0] * 1280
        b = a.copy()
        for t, peers in enumerate(lab, 1):
            advance(peers.tolist(), a, b)
            a[x] = b[y] = t
            for u, j in events:
                if u == t:
                    reach[x, u, j] = a[j]
                    reach[y, u, j] = b[j]
    return reach


def independent_masks(lab, anchors):
    result = np.zeros(lab.shape[:2], int)
    for v, (i, j) in enumerate(anchors):
        for direction in (-1, 1):
            a = [0] * 1280
            a[j] = 1 << v
            b = a.copy()
            t = i
            while 1 <= t + direction <= len(lab):
                slots = lab[t] if direction > 0 else lab[t - 1, :, ::-1]
                advance(slots.tolist(), a, b)
                t += direction
                result[t - 1] += a
    return result


@pytest.mark.parametrize("key", signed.SOURCES)
def test_sharp(key):
    data = json.loads((signed.HERE / "signed.json").read_bytes())[key]
    meta, rel, pf = signed.prepare(key)
    assert json.loads(json.dumps(meta)) == {k: data[k] for k in meta}
    h, lab, n = signed.radar.packet(key)
    anchors = signed.SOURCES[key]
    masks = independent_masks(lab, anchors)
    np.testing.assert_array_equal(masks, signed.census(h, lab, anchors))
    assert len(data["other_closes"]) == 1
    assert all(v["number"] == 0 for v in data["other_closes"].values())
    assert data["patterns"] == 63
    assert all(row[-1] for row in data["events"][:37])
    events = [(t, j) for t, j, _ in data["events"]]
    assert len(events) == len(set(events))
    reach = past(lab, events)
    graph = np.array(
        [[i != j and reach[i[1], j[0], j[1]] >= i[0] for j in events] for i in events]
    )
    signed.dimension.validate(graph[:37, :37])
    idx = data["off_axis"]
    np.testing.assert_array_equal(graph[np.ix_(idx, idx)], rel)
    # Check all central events on the recorded clock, including comparisons
    # after the prefix by monotonicity once an earlier reply exists.
    from ..seat_radar.test_read import reference_bounds

    r = reference_bounds(lab)
    for (t, j), bounds in zip(events, data["bounds"], strict=True):
        assert r[t - 1, j].tolist() == bounds
        assert bounds[1] <= len(lab)
    for name, m in [("small", data["core"]), ("moving", len(rel))]:
        row = data[name]
        fit = row["fit"]
        assert fit and fit["grid"] == signed.centre.GRID
        gap = signed.centre.validate(
            fit["coordinates"], rel[:m, :m], pf[:m], size=meta["axis"]
        )
        assert gap == fit["min_abs_square"] > 0
        N = m + meta["axis"]
        assert row["events"] == N and row["pairs"] == N * (N - 1) // 2
        # Also check the whole list of coordinates together, with the
        # first 125 or 652 entries on the central inertial worldline.
        ticks = np.arange(1, meta["axis"] + 1)
        expected = np.block(
            [
                [ticks[:, None] < ticks, ticks[:, None] <= pf[:m, 0]],
                [pf[:m, 1, None] <= ticks, rel[:m, :m]],
            ]
        )
        xyz = [[int(t) * fit["grid"], 0, 0, 0] for t in ticks] + fit["coordinates"]
        assert signed.dimension.verify(xyz, expected) > 0
    # Proper duration through the first three consecutive closes.
    path = [idx.index(events.index(tuple(p))) for p in data["tail"][:3]]
    t, r = [data["bounds"][idx[i]] for i in (path[0], path[-1])]
    assert (1 + r[0] - t[0]) * (1 + r[1] - t[1]) < 4


@pytest.mark.parametrize("key", signed.SOURCES)
def test_seven(key):
    from . import seven

    doc = json.loads((signed.HERE / "seven.json").read_bytes())[key]
    assert seven.report(key) == doc
    h, t, y = signed.clock.read(key)
    anchor = [(t, j) for t, j, _ in doc["anchors"]]
    assert len(set(anchor)) == 7
    profiles = independent_masks(t["lab"], anchor)
    np.testing.assert_array_equal(profiles, signed.census(h, t["lab"], anchor))
    actual = set()
    for i, mask, label, j, answer, n in doc["witnesses"]:
        assert (label, j) not in anchor and abs(answer) == 1 and n > 0
        assert profiles[label - 1, j] == mask and y[label - 1, j] == answer
        assert i == min(mask, 127 - mask)
        actual.update((mask, 127 - mask))
    assert actual == set(range(128))
    assert seven.possible(key)[0] == anchor[-1]
