"""Exact comparison of the two crossing histories and adverse control."""

from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from . import middle_sign as m
from .test_history_sign import above, below
from ...research.repair_geometry import colour
from ...runner import check

DATA = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay():
    check(m.read(), DATA)


def test_uniform_and_adverse():
    assert DATA["unit"] == 10**9
    assert list(map(int, DATA["free"])) == list(range(4, 77, 4))
    for t, row in DATA["free"].items():
        for a, b, c in zip(
            row["positive"], row["negative"], row["answer"], strict=True
        ):
            assert abs(10**9 + a - b - 2 * c) <= 2
        above(
            [2 * a - b for a, b in zip(row["odd"], row["meeting"], strict=True)],
            4500000,
        )
        if int(t) >= 36:
            above(row["answer"], 501140000)
            below(row["answer"], 506800000)
        if int(t) == 20:
            assert row["answer"][0] < 499700000
    for row in DATA["controls"]["after_one"]:
        assert row["meeting"] > 0.25
        assert abs(row["odd"] / row["meeting"] - 5 / 6) < 1e-12
        assert abs(row["answer"] - 0.5) < 1e-12
    assert min(DATA["controls"]["ignoring_site_7"]) > 0.638
    one, two, three = DATA["controls"]["after_split"]
    assert abs(one["answer"] - 0.5) < 1e-12
    assert two["answer"] < 0.496 and three["answer"] > 0.508
    for row in DATA["split_on_six_inputs"].values():
        assert min(row) > 9e-8


def test_ordered_turns():
    # Enlarge the support to all placements and all unlike moves.
    for initial in combinations(range(12), 6):
        sites = {(initial, ())}
        for layer in DATA["layers"][:3]:
            for j in layer:
                choices = set()
                perm = {j: j + 1, j + 1: j}
                for word, turns in sites:
                    if j in word and j + 1 in word:
                        choices.add((word, (*turns, word.index(j) + 1)))
                    else:
                        choices.add((word, turns))
                        moved = tuple(sorted(perm.get(i, i) for i in word))
                        choices.add((moved, turns))
                sites = choices
        for word, turns in sites:
            if word[2:4] != (5, 6):
                continue
            assert 3 not in turns
            if initial == (3, 4, 5, 6, 8, 9):
                assert turns == ((5, 2, 1, 4) if 7 in word else (5, 2, 1))
    assert DATA["layers"][-1] == [5]


def test_exact_phase():
    names, columns = colour.products()
    d = sp.Matrix(columns[:, 0]) / 6

    def swap(y, j):
        return y[colour.action(names, j - 1, j), :]

    def turn(y, j):
        return ((y + sp.I * swap(y, j)) / (1 + sp.I)).expand()

    def moment(y):
        return (
            (y.H * d)[0] * (d.T * swap(y, 3))[0] - (y.H * d)[0] * (d.T * y)[0] / 3
        ).expand()

    x = turn(turn(turn(turn(d, 3), 5), 2), 1)
    assert (x.H * swap(x, 3))[0].expand() == -sp.Rational(2, 3)
    assert moment(x) == (-8 + 6 * sp.I) / 27
    assert moment(turn(x, 4)) == (-13 - 9 * sp.I) / 54
    phase = (3 + 4 * sp.I) / 5
    assert complex(phase) == m.PHASE
    assert sp.re(phase.conjugate() * moment(x)) == 0
