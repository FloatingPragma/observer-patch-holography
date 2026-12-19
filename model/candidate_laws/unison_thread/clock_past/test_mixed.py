"""Recheck finite clock patterns without fitting coordinates or changing schedules."""

import json
from itertools import combinations
import numpy as np

from . import dimension, hill, mixed, order, pack


def load(name):
    return json.loads((pack.HERE / name).read_bytes())


def graph(doc):
    rows = doc["future"]
    a = np.zeros((len(rows), len(rows)), bool)
    for i, row in enumerate(rows):
        a[i, row] = True
    return a


def test_choice_without_self_queries():
    rng = np.random.default_rng(13)
    raw = np.triu(rng.integers(0, 2, (23, 23)).astype(bool), 1)
    mask = raw | raw.T
    packed = hill.packed(mask)
    for indices in combinations(range(7), 5):
        chosen = list(indices)
        score = hill.replacements(mask, chosen, packed)
        for j, num in enumerate(score):
            if j not in chosen:
                signatures = mask[chosen + [j]].T @ (1 << np.arange(6))
                assert num == len(set(np.delete(signatures, chosen + [j])))


def test_mixed_readings():
    info, packet, _ = order.packet()
    for mode in ("versions", "contacts"):
        events, rel = mixed.panel(info, packet, mode)
        if mode == "versions":
            saved = load("versions5.json")
            g = rel[np.ix_(saved["ids"], saved["ids"])]
            dimension.validate(g)
            np.testing.assert_array_equal(
                g, mixed.check(info, packet, mode, [events[i] for i in saved["ids"]])
            )
            c = saved["chart"]
            assert dimension.verify(c["tx_yz"], g) == c["min_squared_margin"]
        doc = load(f"hill-{mode}.json")
        points = [(s, h) for s, h, _ in doc["events"]]
        for t, h, v in doc["events"]:
            assert packet["sign"][t - 1, h] == v != 0
        idx = [events.index(p) for p in points]
        g = rel[np.ix_(idx, idx)]
        np.testing.assert_array_equal(g, mixed.check(info, packet, mode, points))
        seen = (g | g.T)[:6, 6:].T @ (1 << np.arange(6))
        assert sorted(set(range(64)) - set(seen)) == doc["missing"]
        if mode == "contacts":
            np.testing.assert_array_equal(g, graph(load("last.json")))
            c = load("last-chart.json")
        else:
            c = load("versions-chart.json")
        assert dimension.verify(c["tx_yz"], g) == c["min_squared_margin"]
        # Recreate the earlier first-start selections, including both 62-mask controls.
        _, score, idx = hill.maximize(rel, 1, False)
        assert score == 62
        masks = (rel | rel.T)[idx].T @ (1 << np.arange(6))
        masks[idx] = 64
        _, sel = np.unique(masks, return_index=True)
        points = np.r_[idx, sel[:-1]]
        c = load(mode + "-chart.json")
        assert (
            dimension.verify(c["tx_yz"], rel[np.ix_(points, points)])
            == c["min_squared_margin"]
        )


def test_complement_projection():
    for path in ["last.json", "repeat/last.json"]:
        rel = graph(load(path))
        assert len(rel) == 69
        for subset in combinations(range(6), 5):
            indices = list(subset) + list(range(6, 69))
            m = (rel | rel.T)[list(subset), 6:].T @ (1 << np.arange(5))
            assert len(indices) == 68 and set(m) == set(range(32))
