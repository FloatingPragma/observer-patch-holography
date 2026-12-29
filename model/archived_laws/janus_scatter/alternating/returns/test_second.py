import json
from pathlib import Path

from . import second, traffic, trial, watch
from ..echo import blind, chart
from ... import law, reader


def test_replay_the_silent_error():
    near = law.network.levels()[1][0].across.tolist()
    edges, wiring = trial.links(near), reader.wiring(near)
    rings = {x: ring for ring in blind.cycles(edges) for x in ring}
    sizes = {x: len(row) for x, row in rings.items()}
    i, j, seed = next(case for case in second.cases(edges) if case[2] == 49100582)
    assert (i, j) == (2, 102)
    launch = [x for x in range(240) if edges[x] not in (i, j)]
    raw = law.settle(1, seed, "agreement", negatives=launch)
    books = law.turn.record(1, raw)["books"]
    book = books[11]
    assert [r for r in range(5, 13) if not chart.inputs(book, wiring[11], r)[0]] == [5, 11]
    assert watch.evaluate(near, sizes, book, wiring[11], 11, 0, 5, 11) == (
        "wrong_single", False, {0})
    assert [t for t in range(6, 12) if not watch.regular(book, 0, t-1, t)] == [6, 11]
    paths = list(traffic.continuations(edges, ((i, j),)))
    assert len(paths) == 1
    assert traffic.code(near, paths[0]) == trial.signature(books)


def test_second_sweep_accounting():
    a = json.loads(Path(__file__).with_name("second.json").read_text())
    assert a["count"] == 4*239
    assert sum(n for x, y, n in a["meetings"] if x != y) == 33
    assert sum(n for _, k, n in a["widths"] if k == 1) == 8267
    assert sum(n for _, _, _, n in a["scheduled"]) == 2*a["count"]
    assert sum(n for _, _, _, n in a["events"]) == 1880
    for status, clear, certified, _ in a["scheduled"]+a["events"]:
        if status != "overlap":
            assert clear == certified == int(status in ("correct", "tie"))
    assert a["mistakes"] == [[2, 102, 33, 5, 11, [0]]]
