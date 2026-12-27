from collections import Counter
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import pytest

from . import ranging, surface
from .. import reader as paths
from ... import law, reader
from ...motion.chart import links


def test_front_constraints():
    # (number of neighbours already reached, pulse at first possible arrival)
    totals = []
    for level in (0, 1):
        near = law.network.levels()[level][0].across.tolist()
        edges = links(near)
        count = Counter()
        for i, t in product(range(len(edges)), (-1, 1)):
            path = paths.path(edges, i, t)
            d = paths.distances(near, i//3)
            for h, distance in d.items():
                if distance < (5, 11)[level]:
                    k = sum(d[j] == distance-1 for j in near[h])
                    count[k, int(path[distance][0]//3 == h)] += 1
        totals.append(count)
    assert totals == [{(0, 1): 120, (1, 0): 1440, (1, 1): 360, (2, 0): 240, (2, 1): 120},
                      {(0, 1): 480, (1, 0): 21120, (1, 1): 3360, (2, 0): 11760, (2, 1): 1200}]


def test_best_erasure_floor():
    # Entries 0 through 5 determined by first response and quiet background.
    scores = {}
    for a, b in product((0, 1), repeat=2):
        f = [0, 1, 1, 1, 1, 1, a, b]
        pulse = sum(f[2*sum(x)] != f[2*sum(x)+1] for x in product((0, 1), repeat=3))
        turn = sum(f[2*(x+y)+z] != f[2*(x+y+1)+z] for x, y, z in product((0, 1), repeat=3))
        scores[a, b] = min(pulse, turn)
    assert scores == {(0, 0): 1, (0, 1): 2, (1, 0): 2, (1, 1): 1}
    assert [k for k, v in scores.items() if v == 2 and k[0] <= k[1]] == [(0, 1)]


@pytest.mark.parametrize("level", [0, 1])
def test_one_launch(level):
    near = law.network.levels()[level][0].across.tolist()
    wiring = reader.wiring(near)
    seed, marks, _, _ = next(ranging.prepare(level, links(near)))
    books = law.settle(level, seed, "agreement", negatives=marks)
    for k in (1, 2):
        assert books == law.settle(level, seed, "agreement", order=k, negatives=marks)
    data = law.turn.record(level, books)
    reader.turn.validate(data, level)
    d = paths.distances(near, 0)
    for h, book in enumerate(data["books"]):
        assert ranging.first_change(book) == (d[h] if d[h] < len(book)-2 else -1)
        ranging.inspect(book, wiring[h], "agreement")
    # Recover all turns with the author's latest turn omitted from the update.
    for h, book in enumerate(data["books"]):
        for r in range(1, len(book)-1):
            previous = 1 if r < 3 else book[r-2][0][0]
            flags = [w[0] < 0 for w in book[r][1]]
            source = sum(1 for _ in ranging.trial.read(book, r, wiring[h]))
            assert book[r][0][0] == (-previous if 0 < sum(flags) < 3 or source else previous)


def test_histories():
    data = json.loads(Path(__file__).with_name("ranging.json").read_text())
    for i, row in enumerate(data):
        near = law.network.levels()[i][0].across.tolist()
        graph = [sorted(peers) for peers in near]
        control, run, blind = (row[k] for k in ("echo", "agreement", "directions"))
        assert control["openings"] == run["openings"] and run["count"] == 6*len(near)+1
        assert run["regular"] and run["same"] and run["errors"] == run["variants"] == 0
        assert run["lost"] == (11880, 293760)[i] and control["lost"] == 0
        assert not control["regular"] and control["errors"] == (1085, 21729)[i]
        assert blind["count"] == 64 and blind["turn_errors"] == blind["onset_errors"] == 0
        assert sha256(bytes(j for peers in graph for j in peers)).hexdigest() == run["graph"]
        expected = Counter()
        for h in range(len(near)):
            for d in paths.distances(near, h).values():
                expected[d if d < (5, 11)[i] else -1] += 1
        assert dict(run["histogram"]) == expected
        assert (run["euler"], dict(run["faces"])) == (2, {5: 12, 6: 30} if i else {5: 12})
        assert surface.reconstruct([list(reversed(r)) for r in graph]) == (2, dict(run["faces"]))
    with pytest.raises(ValueError):
        surface.reconstruct([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
