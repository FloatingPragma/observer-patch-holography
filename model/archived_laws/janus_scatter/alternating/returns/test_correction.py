from collections import Counter
from itertools import product
import json
from pathlib import Path

from . import clocks, correction, finite, trial
from ..echo import blind
from ... import law


def test_all_slips_and_the_known_error():
    for a, b, c in product((-1, 1), repeat=3):
        assert clocks.quarter((a, b), 1+correction.slip(a, b, c)) == (b, c)
    near = law.network.levels()[1][0].across.tolist()
    edges = trial.links(near)
    sizes = {i: len(r) for r in blind.cycles(edges) for i in r}
    launch = [x for x in range(240) if edges[x] not in (2, 102)]
    books = law.turn.record(1, law.settle(1, 49100582, "agreement", negatives=launch))["books"]
    a, b = [clocks.stamp(near, 11, 0, books[11], r, sizes) for r in (5, 11)]
    total = correction.log(books[11], 0)
    assert a == b
    assert correction.correct(a, b, total[11]-total[5]) == {6}


def test_shared_edges_and_next_meetings():
    near = law.network.levels()[1][0].across.tolist()
    edges = trial.links(near)
    rings = {x: [i//3 for i in row] for row in blind.cycles(edges) for x in row}
    for x, left in rings.items():
        h, k = divmod(x, 3)
        right = rings[3*h+(k+1) % 3]
        assert len(set(left) & set(right)) == 2
        a, b = left.index(h), right.index(h)
        assert left[(a-1) % len(left)] == right[(b+1) % len(right)]
        meetings = [d for d in range(1, 11)
                    if left[(a+d) % len(left)] == right[(b+d) % len(right)]]
        assert meetings == ([6] if len(left) == len(right) == 6 else [])


def test_all_histories_and_ambiguities():
    near = law.network.levels()[1][0].across.tolist()
    _, summary = finite.tables(near, trial.links(near))
    data = json.loads(Path(__file__).with_name("correction.json").read_text())
    assert json.loads(json.dumps(summary)) == data["catalogue"]
    assert summary["unrestricted"] == 31920 and summary["allowed"] == 31320
    assert summary["ambiguous"] == [240]+[0]*9+[60, 300]
    counts = Counter()
    for _, _, _, result, n in data["counts"]:
        counts[result] += n
    assert counts == {"broken": 26489, "correct": 260520, "tie": 991}
    assert [1, -1, 1, 0, -1, 6] in data["three"]
