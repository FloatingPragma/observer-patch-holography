"""Exercise the actual ticket source and every delivered reply."""

import json
from math import log, sqrt
from pathlib import Path

import pytest

from . import audit, compare, law, menu, trial
from .exact import Q, ROOT


def read(name):
    return json.loads(Path(__file__).with_name(name).read_text(encoding="utf-8"))


def number(x):
    return float(x.a) + float(x.b) * sqrt(5)


def test_opening_books():
    report = trial.survey()
    assert report == read("trial.json")
    for row in report["blocks"]:
        p = row["input"]
        n = row["count"] * (20, 80)[row["level"]]
        a, b = [5 * (1 + menu.dot(p, q)) / 16 for q in (0, 2)]
        answers = [a, b, 1 - a - b]
        for x, expected in zip(row["counts"], answers, strict=True):
            assert abs(sum(x) / n - number(expected)) < sqrt(log(144 / 0.05) / (2 * n))


def test_changed_detector_books():
    report = compare.survey()
    assert report == read("compare.json")
    for p in range(12):
        a, b, c = report["blocks"][3 * p : 3 * p + 3]
        assert [d["input"] for d in (a, b, c)] == [p] * 3
        assert [sum(d["preceding"]) for d in (a, b, c)] == [0, 0, 640]
        for x, y, z in zip(a["counts"], b["counts"], c["counts"], strict=True):
            assert abs((x + y - 2 * z) / 1280) < sqrt(
                (1 / 1280 + 1 / 640) * log(72 / 0.05) / 2
            )


def test_schedule_replay_and_corrupted_record():
    start = [h % 12 for h in range(20)]
    books = law.settle(0, 3419, start)
    assert all(books == law.settle(0, 3419, start, order=o) for o in (1, 2))
    assert audit.independent(0, 3419, start, books) == 5
    bad = [list(book) for book in books]
    bad[0][1] = bad[0][1]._replace(received=())
    with pytest.raises(ValueError):
        audit.independent(0, 3419, start, bad)


def test_registered_zero_and_scalar_outlets():
    rows = (menu.sharp_outlet(0, 0), menu.Outlet((2, -1), ROOT / 5, (Q(),) * 6))
    m = menu.compile_menu((*rows, menu.remainder(iter(rows), (1, 1))))
    books = law.settle(0, 829, [0] * 20, registered=m)
    assert audit.independent(0, 829, [0] * 20, books, registered=m) == 5
    assert all(b[0].reply.page.q in (1, 2) for b in books)
    with pytest.raises(ValueError):
        law.settle(0, 1, [0] * 20, registered=menu.Menu(m.outlets, (), (), ()))
    with pytest.raises(ValueError):
        law.settle(0, 2, [0] * 20, question=lambda h, r: (7, -1))
