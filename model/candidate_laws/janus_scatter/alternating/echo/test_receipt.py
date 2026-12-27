from itertools import product
import json
from pathlib import Path

import pytest

from . import receipt
from .. import reader as paths
from ... import law, order, reader


def test_local_induction():
    # At a first arrival a nearer neighbour has this home as a later neighbour.
    for source, prior in product((False, True), product((False, True), repeat=3)):
        reached = any(prior) or source
        writes = source or (any(prior) and not all(prior))
        assert reached == (writes or any(prior))
        if reached and not all(prior):
            assert writes
    assert receipt.listen([(1, (0, 0, 0)), (0, (-1, -1, -1))]) == 1
    assert receipt.listen([(1, (0, 0, 0)), (0, (1, 1, 1))]) == -1


@pytest.mark.parametrize("level", [0, 1])
def test_another_random_booking(level):
    near = law.network.levels()[level][0].across.tolist()
    data = law.turn.record(level, law.settle(level, 48600157, "agreement"))
    reader.turn.validate(data, level)
    books = data["books"]
    sources = [(r, h) for r, h, k in receipt.sources(near, books) if k % 2]
    stop = len(books[0])-2
    measured = []
    for h, book in enumerate(books):
        # Remove every copy and every signed page before measuring the onset.
        stripped = [(w[:1] if w else None, [v[:1] for v in reversed(heard)], [])
                    for w, heard, _ in book]
        measured.append(receipt.observe(stripped))
        distances = paths.distances(near, h)
        when = min(r+distances[j] for r, j in sources)
        assert measured[-1] == (when if when <= stop else -1)
    assert receipt.nearest(near, sources, stop) == measured
    assert receipt.nearest(near, [], stop) == [-1]*len(near)


def test_all_pair_orbits():
    near = law.network.levels()[1][0].across.tolist()
    rotations = list(order.charts(near))
    seen = set()
    for x, y in receipt.pairs(near, 1):
        orbit = {tuple(sorted((f[x][0], f[y][0]))) for f in rotations}
        assert not seen.intersection(orbit)
        seen.update(orbit)
    assert len(seen) == 3160


def test_receipts():
    path = Path(__file__).parent
    original = json.loads((path/"ranging.json").read_text())
    data = json.loads((path/"receipt.json").read_text())
    for i, row in enumerate(data):
        assert row["calibration"] == original[i]["agreement"]["books"]
        pairs = row["pairs"]
        assert pairs["receipt_errors"] == 0
        assert pairs["count"] == 4*len(receipt.pairs(law.network.levels()[i][0].across.tolist(), i))
        ordinary = row["ordinary"]
        assert ordinary["count"] == 128 and ordinary["errors"][0] == 0
        assert min(ordinary["errors"][1:]) > 0
    assert data[1]["pairs"]["witness"][0][:3] == [-1, -1, 3]
    assert data[1]["pairs"]["witness"][0][3] != 3
    assert data[1]["pairs"]["witness"][0][4] == 3
