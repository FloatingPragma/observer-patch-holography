"""Check masked question matching, disjoint supports and held-out comparisons."""

import json
from itertools import product
from math import comb
import pytest
from . import match as m


def test_delay():
    own = lambda i, j: tuple(range(100 * i + j, 100 * i + j + 3))
    for offsets in product(range(2), repeat=3):
        streams = [
            (own(i, d), tuple(own(j, d - 1) for j in range(3) if j != i))
            for i, d in enumerate(offsets)
        ]
        links, skips = m.align(streams)
        assert len(links) == 3 and all(u + v == 2 for u, v in links.values())
        assert skips == tuple(max(offsets) - d for d in offsets)
    with pytest.raises(ValueError, match="disconnected"):
        m.align([(own(0, 0), ()), (own(1, 1), ())])
    repeated = [((1, 1, 1), ((1, 1, 1),))] * 2
    with pytest.raises(ValueError, match="ambiguous"):
        m.align(repeated)
    with pytest.raises(ValueError, match="disconnected"):
        m.align(repeated, True)


def test_patches():
    graph = m.law.network.levels()[1][0].across.tolist()
    groups = []
    for h in (0, 58):
        ball = {i for i, d in enumerate(m.reader.distances(graph, h)) if d <= 4}
        v, w = map(set, m.clocks.detector(h))
        assert v <= ball and len(ball) == 29 and len(w - ball) == 4
        groups.append(ball | w)
        for size in (ball, ball | w):
            assert sum(j in size for i in size for j in graph[i]) == 2 * (len(size) + 8)
    assert groups[0].isdisjoint(groups[1])


def test_actual_windows():
    seed = 14389000
    graph = m.law.network.levels()[1][0].across.tolist()
    books = m.law.settle(1, seed)
    for h in (0, 58):
        stats = m.Counter()
        m.patch(books, graph, h, seed, 1, stats, False, True)
        assert stats["aligned"] == stats["perfect"] == 1


def test_counts():
    data = json.loads(m.RECORD.read_text(encoding="utf-8"))
    assert [row["first"] for row in data] == [14388000, 14389000]
    assert (
        data[0]["pages"]
        == json.loads(m.clocks.RECORD.read_text(encoding="utf-8"))["pages"]["echo"]
    )
    for row in data:
        for reader in ("strict", "cycles"):
            for name, size in (("single", 29), ("paired", 33)):
                result = row[reader][name]
                assert result["matched"] == result["both"] > 0
                for index, patch in enumerate(result["patches"]):
                    n = patch["aligned"]
                    assert (
                        patch["false_edges"]
                        == patch["missing_edges"]
                        == patch["nonunit"]
                        == 0
                    )
                    assert patch["perfect"] == n and patch["correct"] == patch["active"]
                    assert patch["differences"] == comb(size, 2) * n
                    assert patch["cycles"] == 9 * n
                    assert patch["links"] == (size + 8) * n
                    assert patch["ignored"] < n
                    if reader == "strict":
                        assert n + patch.get("ambiguous", 0) == row["count"]
                    else:
                        assert (
                            n
                            + patch.get("disconnected", 0)
                            + patch.get("unresolved", 0)
                            == row["count"]
                        )
                        assert n >= row["strict"][name]["patches"][index]["aligned"]
