import json

import numpy as np
import pytest

from . import read
from .. import certify
from ...compass import archive


def saved():
    return json.loads((read.HERE / "result.json").read_bytes())


def test_fixed_budget_and_first_hit():
    expected = saved()
    result = read.search()
    for key in ("attempts", "receivers", "active", "contacts", "hands", "six"):
        assert result[key] == expected[key]
    for key in ("events", "future", "query_counts", "incomparable", "directed"):
        assert result["five"][key] == expected["five"][key]
    assert result["five"]["chart"] is not None
    assert result["attempts"][0]["label"] == read.LABELS[0]
    assert result["attempts"][-1]["draws"] == read.DRAWS


def test_preserved_integer_chart_and_mask():
    _, labels, words, signs = read.unpack()
    prefix = archive.answers(read.KEY)
    np.testing.assert_array_equal(signs[: len(prefix)], prefix)
    five = saved()["five"]
    events = [(t, h) for t, h, s in five["events"]]
    assert all(s and s == signs[t - 1, h] for t, h, s in five["events"])
    reverse = certify.mates(labels, words, signs)
    graph = certify.successors(reverse, events)
    assert certify.patterns(events, graph) == list(range(32))
    coords = five["chart"]["tx_yz"]
    assert certify.verify_pairs(events, coords, graph) == five["integer_check"]
    assert certify.anchors(coords) == five["determinant"] != 0
    with pytest.raises(ValueError, match="interval"):
        certify.verify_pairs(events, [[-t, *v] for t, *v in coords], graph)
    t, h = events[0]
    signs[t - 1, h] = 0
    with pytest.raises(ValueError, match="hand mask"):
        certify.mates(labels, words, signs)


def test_lexical_cap_on_artificial_incidence():
    mask = np.array([[False, True, False, True], [False, False, True, True]])
    assert read.lexical(mask, 2, 1) == (1, None)
    count, hit = read.lexical(mask, 2, 2)
    assert count == 2
    assert hit[1].tolist() == [0, 1] and hit[2] == [1, 2, 4, 8]
    assert read.lexical(mask[:, :-1], 2, 2) == (2, None)
