"""Check every branch with the actual B exchange and terminal sharp labels."""

from fractions import Fraction
from itertools import product
import json

import numpy as np

from . import blind_bins as b

n = b.ex.h.n


def test_replay():
    joint = np.zeros((4, 4, 20, 20), complex)
    for i, signs in enumerate(product((0, 1), repeat=5)):
        k = n.ID
        for j, (link, odd) in enumerate(zip((1, 3, 0, 2, 4), signs, strict=True)):
            if j == 2:
                k = n.B @ k
            k = (n.ID + (-1) ** odd * n.swap(link)) @ k / 2
        c = next(t for t, g in enumerate(b.ex.BINS) if i in g)
        for row, word in zip(k, n.WORDS, strict=True):
            e = b.decode(*signs[:3], signs[4], word[0] // 4, word[4] // 4, word[5] // 4)
            joint[c, e] += np.outer(row.conj(), row)
    assert np.array_equal(joint.sum((0, 1)), n.ID)
    assert np.array_equal(
        128 * np.trace(joint, axis1=2, axis2=3),
        320 * np.array([[1, 1, 1, 1], [1, 1, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]]),
    )
    coarse = joint.sum(1)
    assert b.ex.h.c.exact_rows(
        [32 * (coarse[1] + 2 * sum(coarse[2:])) - 9 * n.Q]
    ).is_zero()
    assert np.array_equal(joint.sum(0), b.panel()[1])


def test_support_and_receipt():
    data = json.loads(b.OUT.read_text())
    assert data == json.loads(json.dumps(b.report()))
    x = data["class0_exclusive_out_of_1280"]
    assert x["best_six"] == 608 < 640
    assert {name for name, count in x["drop_one"].items() if count >= 640} == {
        "x1",
        "x2",
    }
    assert data["marginal_letter_bits_per_V0"] == -105 / 4
    records, _ = b.panel()
    # Common recorded outcomes for classes 2 and 3, and for 1 and 2.
    assert records[1, 1, 0, 0, 0, 0, 1, 1] == [0, 0, 16, 16]
    assert records[0, 1, 0, 1, 0, 1, 0, 1] == [0, 6, 6, 0]


def test_all_marginal_witnesses():
    data = json.loads(b.OUT.read_text())["marginal"]
    assert data["partial_sums"] == [3556, 1386] and data["matches"] == 6
    rules = data["gain_witnesses"]
    assert set(rules) == {"-17/64", "-29/128", "-7/32", "-27/128", "-11/64"}
    assert all(len(rule) == 256 for rule in rules.values())
    joint = np.zeros((len(rules), 4, 4, 20, 20), complex)
    for i, signs in enumerate(product((0, 1), repeat=5)):
        k = n.ID
        for j, (link, odd) in enumerate(zip((1, 3, 0, 2, 4), signs, strict=True)):
            if j == 2:
                k = n.B @ k
            k = (n.ID + (-1) ** odd * n.swap(link)) @ k / 2
        c = next(j for j, g in enumerate(b.ex.BINS) if i in g)
        for row, word in zip(k, n.WORDS, strict=True):
            code = (i >> 3) * 4 + 2 * signs[2] + signs[4]
            for x in word[:2] + word[4:]:
                code = code * 2 + x // 4
            effect = np.outer(row.conj(), row)
            for j, rule in enumerate(rules.values()):
                joint[j, c, int(rule[code])] += effect
    for gain, table in zip(map(Fraction, rules), joint, strict=True):
        assert np.array_equal(
            128 * np.trace(table, axis1=2, axis2=3),
            320 * np.array([[1, 1, 1, 1], [1, 1, 0, 0], [1, 0, 0, 0], [1, 0, 0, 0]]),
        )
        e = table.sum(0)
        score = e[1] + 2 * (e[2] + e[3])
        assert b.ex.h.c.exact_rows(
            [gain.denominator * score - gain.numerator * n.Q]
        ).is_zero()
