"""Exercise the same preparations as the Collider controls, including failures."""

from decimal import Decimal, localcontext
from hashlib import sha256
import json
from math import fsum, log, sqrt

import pytest

from . import law, reader, trial


@pytest.mark.parametrize("level", [0, 1])
def test_control_books(level):
    row = json.loads((trial.HERE / "results.json").read_text())["controls"][level]
    assert (row["level"], row["seed"]) == (level, 32)
    arms = ((1, -1, "vote"), (1, 0, "vote"), (1, -1, "det"), (-1, -1, "det"))
    for (hand, flip, route), expected in zip(arms, row["digest"], strict=True):
        for order in range(3):
            books = law.settle(level, 32, hand, flip, route, order)
            data = law.record(level, books)
            reader.validate(data, level)
            assert sha256(trial.canonical(data)).hexdigest() == expected
            assert len(books[0]) == (7, 13)[level]
            assert len(reader.panel(data["near"])) == (7, 31)[level]


def test_irrational_boundaries_stop():
    for a, b, d in ((5, -1, 10), (10, -2, 10), (3, 1, 8), (5, 1, 8), (3, -1, 8), (5, -1, 8)):
        with localcontext() as ctx:
            ctx.prec = 60
            cut = int(law.SIZE * (a + b*Decimal(5).sqrt()) / d)
        with pytest.raises(ArithmeticError, match="Unresolved"):
            law.below(cut, a, b, d)
        assert law.below(cut-1, a, b, d)
        assert not law.below(cut+1, a, b, d)


def test_disclose_all_six_decisions():
    rows = json.loads((trial.HERE / "results.json").read_text())["runs"]
    assert [(r["level"], r["hand"]) for r in rows] == [
        (level, hand) for level in (0, 1) for hand in (1, -1, 2)
    ]
    misses = []
    for row in rows:
        level, h = row["level"], row["hand"]
        _, start, count = trial.SERIES[level]
        assert (row["first"], row["count"]) == (start, count)
        n, total = row["votes"]
        assert n == count * (20 * 5, 80 * 11)[level] * 3
        target = (0 if h == 2 else h) * sqrt(5)/72
        assert abs(total/n-target) < sqrt(2*log(480)/n)
        entries = row["entries"]
        assert [r[:2] for r in entries] == [
            [i, count * (7, 31)[level]] for i in range(2, (6, 12)[level], 2)
        ]
        scores = {-1: fsum(r[2] for r in entries), 1: fsum(r[3] for r in entries), 2: 0}
        for other in scores.keys() - {h}:
            gap = scores[h] - scores[other]
            assert gap > 0
            if gap < log(480):
                misses.append((level, h, other))
    assert misses == [(0, -1, 2), (0, 2, 1)]
