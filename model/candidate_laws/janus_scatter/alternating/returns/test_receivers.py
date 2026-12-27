import json
from pathlib import Path

from . import finite, receivers, traffic, trial
from ... import law, order


def test_corner_dictionary_and_missing_bit():
    near = law.network.levels()[1][0].across.tolist()
    edges = trial.links(near)
    authors = receivers.listeners(near, edges)
    assert authors[0][0] == 3 and 19 not in authors
    index = receivers.catalogue(near, edges, authors)
    assert [n for n, _ in index] == [5, 5, 5, 5, 7, 7, 9, 9, 11]
    assert traffic.back(edges, 37, (None,)*8) == 41
    seen = set()
    for m in order.charts(near):
        corner = m[0][0]
        seen.add(corner)
        pair = tuple(sorted(receivers.translated(m, x) for x in (0, 21)))
        paths = list(traffic.continuations(edges, (pair,)))
        assert len(paths) == 2
        keys = []
        for path in paths:
            turns = tuple(finite.turns(near, path))
            key = tuple(tuple(h for h in row if h in authors) for row in turns)
            assert receivers.decode(index, key) == list(path[1:10])
            keys.append(key)
        assert paths[0][:9] == paths[1][:9] and paths[0][9] != paths[1][9]
        assert keys[0][:-1] == keys[1][:-1]
        assert set(keys[0][-1]) ^ set(keys[1][-1]) == {corner}
    assert seen == set(authors)


def test_translated_cases():
    folder = Path(__file__).parent
    data = json.loads((folder/"receivers.json").read_text())
    assert data["original"] == json.loads((folder/"correction.json").read_text())["books"]
    assert data["both"] == len(data["positives"]) == 60
    assert all(0 < n < 12 for n in data["positives"])
    assert sum(data["positives"]) == 382
    assert data["pairs"] == 8640
