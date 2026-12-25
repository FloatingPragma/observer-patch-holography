"""Independent row ranks and end-to-end checks for the paired detector."""

from itertools import product
import json

import numpy as np
import pytest

from . import field, paired as p


def rank(columns):
    # Transpose first. Eliminate rows from low to high without the reader's pivots.
    matrix = np.array(
        [list(x.to_bytes(100, "little")) for x in columns], dtype=np.uint8
    )
    rows = np.unpackbits(matrix, axis=1).T.copy()
    i = 0
    for v in rows.T:
        nonzero = np.flatnonzero(v[i:])
        if not len(nonzero):
            continue
        j = i + nonzero[0]
        rows[[i, j]] = rows[[j, i]]
        rows[i + 1 :] ^= v[i + 1 :, None] * rows[i]
        i += 1
    return i


def test_seven_words():
    assert sorted(sum(p.GROUPS, ())) == list(range(80))
    for group, short in zip(
        p.GROUPS, [(78, 78, False), (78, 78, True), (77, 77, True)], strict=True
    ):
        for end, target in [(6, short), (7, (78, 78, True))]:
            visible = p.window(group, 1, end)
            columns = []
            difference = 0
            for d in p.BANKS:
                base = p.response(d, 0)[0] & visible
                difference ^= base
                columns.append(
                    [(p.response(d, 1 << i)[0] & visible) ^ base for i in range(80)]
                )
            combined = columns[0] + columns[1]
            separate = rank(combined + [difference]) == rank(combined) + 1
            assert (rank(columns[0]), rank(columns[1]), separate) == target


def test_free_choices():
    for d in p.BANKS:
        assert (d & 129) == 128
        _, _, delta = p.response(d, 0)
        for group in p.GROUPS:
            assert [delta >> h & 1 for h in p.anchors(group)] == [0, 1]
            with pytest.raises(ValueError):
                p.read(group, 1 << 560)
        for a in (0, 1, 1 << 79, 123456789):
            word, signs, _ = p.response(d, a)
            for change, flip in [(p.ALL, (1 << 800) - 1), (d, delta)]:
                assert p.response(d, a ^ change) == (word, signs ^ flip, delta)
            for g in p.GROUPS:
                q = p.read(g, word & p.window(g, 1, 7))
                assert p.alternatives(q)[0] == d and a in p.alternatives(q)[1]
    with pytest.raises(ValueError):
        p.alternatives(1 << 79)


def test_orientation_counts():
    # Fixed axes. Each pair of product parities admits 16 reply triples.
    # Given the first triple's signed directions and relative marks, only
    # one bit survives from the two triples. Enumerate the fibres.
    words = list(product((0, 1), repeat=3))
    for a, b in product((0, 1), repeat=2):
        for marks in words:
            observed = []
            for x, y in product(words, repeat=2):
                if sum(x) % 2 == a and sum(y) % 2 == b:
                    observed.append(
                        tuple(i ^ j ^ m for i, j, m in zip(x, y, marks, strict=True))
                    )
            assert len(observed) == 16
            for word in words:
                assert observed.count(word) == (
                    4 if (sum(word) + a + b + sum(marks)) % 2 == 0 else 0
                )


def test_gateway_pairs():
    z = np.array(list(product(field.PORTS, repeat=3))).reshape(12, -1, 3)
    y = z[::-1, :, ::-1]
    same = p.contrast(z, y)
    assert same == p.contrast(z[:, :, ::-1], y[:, :, ::-1])
    assert same == p.contrast(field.OPPOSITE[z], field.OPPOSITE[y])
    assert same ^ p.contrast(field.OPPOSITE[z], y) == (1 << (z.size // 3)) - 1


def test_fresh_settlements():
    actual = p.run()
    assert actual == json.loads(p.RECORD.read_text(encoding="utf-8"))
    scores = actual["scores"]
    assert scores["multiple"]["matching_variants"] == 48
    assert scores["outside"]["rejected"] == 12
    for name in ("blanks", "multiple"):
        row = scores[name]
        assert row["unanimous"] == row["releases"]
        assert (
            row["reports"] == row["covers"] == row["complete"] == row["cycled_rejected"]
        )
        assert row["two_left"] == row["reports"] * 2
        assert row["targets"] == 240 * row["releases"]
        assert row["product_targets"] == 2 * row["targets"]
        assert all(value == 0 for key, value in row.items() if key.endswith("_misses"))
