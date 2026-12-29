"""Audit the measured modular reference and two-question discrimination."""

import json
from math import acos, atanh, sqrt
from pathlib import Path

import pytest

from . import clock, fringe, menu, modular, proof


def test_invariant_axis_and_dephased_reference_on_every_input():
    # An equal mixture of the two original sharp questions on 4 and 5
    # equals a 6:5:5 mixture of the opening, forward and reverse settings.
    first = modular.initial(0)
    word = modular.WORDS[3]
    plus = clock.change(first, word)
    minus = clock.change(first, word[::-1])
    second = modular.initial(1)
    for k in range(6):

        def x(rows):
            return rows[0].flow[k]

        assert 6 * x(first) + 5 * (x(plus) + x(minus)) == 8 * (x(first) + x(second))
        for q, sign in ((3, 1), (11, -1)):
            a, b = (clock.change(row, modular.WORDS[q]) for row in (first, second))
            assert x(first) + sign * x(second) == x(a) + sign * x(b)
    assert plus != minus


def test_products_by_enumeration():
    for arm in range(3):
        q = 11 if arm == 2 else 3
        for r in range(6):
            n = r // 2 if arm == 1 else r
            for side, expected in enumerate(modular.predicted(arm, r)):
                setting = clock.register(
                    clock.change(modular.initial(side), modular.WORDS[q] * n)
                )
                assert [v.tag for v in setting.outlets] == [(5, 1), (5, -1)]
                for s in (-1, 1):
                    p = menu.network.pole(5, s)
                    a, b = proof.probabilities(setting, p)
                    assert s * (a - b) == expected


def test_books_modular_clock_and_negative_control():
    data = modular.survey()
    assert data == json.loads(
        Path(__file__).with_name("modular.json").read_text(encoding="utf-8")
    )
    means = [modular.measured(row["signs"]) for row in data["blocks"]]
    e = modular.ERROR
    for arm, table in enumerate(means):
        for r, (x, y) in enumerate(table):
            a, b = modular.predicted(arm, r)
            assert abs(x - fringe.real(a)) < e and abs(y - fringe.real(b)) < e
            sign = 1 if arm != 2 else -1
            u, v = table[0]
            assert abs(x - u + sign * (y - v)) < 4 * e
    assert abs(sum(means[2][4]) - sum(means[2][0])) > 4 * e
    assert abs(means[1][3][0] - means[0][3][0]) > 2 * e
    fit = modular.calibration(*means[0][:2])
    expected = acos(-0.6) / (2 * atanh(sqrt((1 + 1 / sqrt(5)) / 2)))
    lo, hi = fit["interval"]
    assert lo < expected < hi
    assert lo < fit["principal"] < hi
    with pytest.raises(ValueError):
        modular.calibration((1, 1), (0, 0))


def test_delivery_schedules():
    for arm in range(3):
        books = modular.settle(731, arm, 0)
        assert books == modular.settle(731, arm, 1) == modular.settle(731, arm, 2)
        modular.replay(731, arm, books)
        for s, a, b in clock.GROUPS:
            assert len(list(modular.read(books[s], a, b))) == 6
