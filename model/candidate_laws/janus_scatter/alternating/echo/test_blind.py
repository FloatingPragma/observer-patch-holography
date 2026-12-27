from collections import Counter
from itertools import product
import json
from pathlib import Path

from . import blind, chart, opening, receipt
from ... import law, reader
from ...motion.chart import links


def test_even_input_has_no_choice():
    for triple in product((-1, 0, 1), repeat=3):
        slots = list(map(bool, triple))
        if sum(slots) % 2 == 0:
            assert list(map(bool, law.alternate(triple))) == slots[1:]+slots[:1]


def test_two_decoders_on_ordinary_readings():
    for level in (0, 1):
        near = law.network.levels()[level][0].across.tolist()
        edges, wiring = links(near), reader.wiring(near)
        table = {x: tuple(law.alternate(x)) for x in product((-1, 0, 1), repeat=3)}
        books = law.turn.record(level, law.settle(level, 48910005, "agreement"))["books"]
        first = tuple(chart.inputs(b, row, 1) for b, row in zip(books, wiring, strict=True))
        n = len(books[0])-2
        full, counts = opening.predict(near, edges, table, first, n)
        assert counts == [receipt.observe(b) for b in books]
        for r in range(n+1):
            assert list(full[r]) == [chart.inputs(b, row, r+1) for b, row in zip(books, wiring, strict=True)]
        occupied = [[int(bool(x)) for x in row] for row in first]
        assert blind.fixed(near, occupied, n)[2] == counts
        assert opening.predict(near, edges, table, [tuple(-x for x in row) for row in first], n)[1] == counts


def test_invisible_tags():
    folder = Path(__file__).parent
    original = json.loads((folder/"opening.json").read_text())
    assert original["errors"] == [[0, 0], [337151, 0]]
    data = json.loads((folder/"blind.json").read_text())
    for i, row in enumerate(data):
        near = law.network.levels()[i][0].across.tolist()
        rings = tuple(blind.cycles(links(near)))
        assert sorted(x for ring in rings for x in ring) == list(range(3*len(near)))
        assert Counter(map(len, rings)) == dict(row["cycles"])
        assert dict(row["isolated"]["first_difference"]) == ({0: 60}, {0: 60, 11: 180})[i]
        assert row["isolated"]["errors"][2] == 0
        assert row["fresh"]["errors"] == ([10494, 2690, 0], [127312, 35253, 0])[i]
    assert data[1]["original"]["books"] == original["books"]
    assert data[1]["original"]["errors"] == [254956, 70853, 0]
