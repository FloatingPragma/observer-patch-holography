from collections import Counter
from itertools import product

import numpy as np
import pytest

from . import certificate, memory, reader, run


def test_symmetric_endpoints_and_code():
    adj = memory.layout()[0]
    opposite = [
        max(memory.distances(i), key=memory.distances(i).get) for i in range(20)
    ]
    generators = [
        [0, 1, 5, 15, 6, 2, 4, 16, 10, 19, 8, 17, 12, 13, 18, 3, 7, 11, 14, 9],
        [0, 4, 3, 2, 1, 7, 6, 5, 9, 8, 11, 10, 14, 13, 12, 16, 15, 19, 18, 17],
    ]
    assert [opposite[i] for i in adj[0]] == adj[13] == [12, 14, 18]
    for g in generators + [opposite]:
        assert sorted(g) == list(range(20))
        for i, row in enumerate(adj):
            assert sorted(g[j] for j in row) == adj[g[i]]
    assert [[g[i] for i in adj[0]] for g in generators] == [[1, 6, 4], [4, 1, 6]]
    for w, spare in product(range(33), (0, 16)):
        assert abs(certificate.determinant(w, spare)) > 3e-20


def test_routes():
    adj = memory.layout()[0]
    d = memory.distances(0)
    assert d == {i: k for k, row in enumerate(reader.SHELLS) for i in row}
    paths = [(0,)]
    for n in range(1, 7):
        paths = [path + (h,) for path in paths for h in adj[path[-1]]]
        have = Counter(
            (adj[0].index(p[1]), adj[13].index(p[-2]), tuple(d[i] for i in p[1:-1]))
            for p in paths
            if p[-1] == 13
        )
        shapes = {5: [(1, 2, 3, 4)], 6: [(1, 2, 2, 3, 4), (1, 2, 3, 3, 4)]}
        assert have == Counter(
            (i, j, s)
            for i, j in product(range(3), repeat=2)
            if i != j
            for s in shapes.get(n, [])
        )


def test_short_prediction_and_price_order():
    for w, shell in run.PANELS:
        sim = memory.opening(w, shell)
        for mode, stop in run.settings(w, shell):
            row = memory.release(sim, mode, stop)[13]
            if stop <= 6:
                target = reader.forecast(w, shell, mode, stop)
                np.testing.assert_allclose(
                    row[: len(target)], target, atol=2e-15, rtol=0
                )
                assert row[len(target) :].sum() < 1e-27
            elif mode == "price":
                assert row[21:].sum() < 1e-27
                tables = reader.pairs(dict(enumerate(row[:21])))
                assert sum(tables[int(shell == 4), int(shell == 1)].values()) < 1e-27
                assert sum(tables[int(shell == 1), int(shell == 4)].values()) > 1e-4


def test_all_reports_and_discrimination():
    panels = reader.load()
    assert [tuple(p["preparation"]) for p in panels] == list(run.PANELS)
    total = 0
    for p in panels:
        w, shell = p["preparation"]
        books = p["reports"]
        assert len(books) == 20
        assert len(p["digests"]) == len(list(run.settings(w, shell)))
        for j, (mode, stop) in enumerate(run.settings(w, shell)):
            n = 0
            for book in books:
                m, t, size, credit, counts = book["stops"][j]
                assert (m, t, size) == (mode, stop, run.SHOTS)
                assert credit == w * sum(counts.values())
                n += sum(counts.values())
            assert n == run.SHOTS
        bands = reader.compare(p)
        total += len(bands)
        if not shell:
            if w == 16:
                assert bands["hand", 6, "plus"][2] > 0.5
                assert bands["bare", 6, "all"][2] > bands["answer", 6, "all"][3]
            else:
                assert bands["hand", 6, "plus"][3] < 0.5
                assert bands["bare", 6, "all"][3] < bands["answer", 6, "all"][2]
        elif w == 32:
            assert bands["answer", 6, "ready"][3] < min(
                bands["home", i][2] for i in range(20)
            )
            assert bands["rate", 0][2] > bands["rate", 1][3]
            assert ("empty", (int(shell == 4), int(shell == 1))) in bands
            assert sum(k[0] == "empty" for k in bands) == 1
    assert total <= 1000


def test_fail_on_reversed_answers():
    panel = reader.load()[-1]
    row = next(
        y for m, n, _, _, y in panel["reports"][13]["stops"] if m == "price" and n == 6
    )
    row["3"], row["4"] = row["4"], row["3"]
    with pytest.raises(ValueError):
        reader.compare(panel)
